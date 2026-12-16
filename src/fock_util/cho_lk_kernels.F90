!***********************************************************************
! This file is part of OpenMolcas.                                     *
!                                                                      *
! OpenMolcas is free software; you can redistribute it and/or modify   *
! it under the terms of the GNU Lesser General Public License, v. 2.1. *
! OpenMolcas is distributed in the hope that it will be useful, but it *
! is provided "as is" and without any express or implied warranties.   *
! For more details see the full text of the license in the file        *
! LICENSE or in <http://www.gnu.org/licenses/>.                        *
!                                                                      *
! Copyright (C) 2026, Roland Lindh                                     *
!***********************************************************************

!***********************************************************************
! Module Cho_LK_Kernels: the kernels of the LK exchange (Aquilante, Pedersen, Lindh,
! J. Chem. Phys. 126, 194106 (2007)) used by Fock_Build_LK (module Fock_Build_LK_Mod).
!
! For one batch of JNUM Cholesky vectors in L_Full, one density (factor orbitals C, symmetry
! block kSym of the orbitals, lSym = Mul(jSym,kSym) of the AO index kept) and its exchange
! output K:
!   LK_Work_Init   points W to the arrays of the caller (once per batch of vectors)
!   LK_Work_Block  sets the density and symmetry block in W
!   LK_Exch_Block  the exchange of that block: slot layout of the half-transformed vectors and
!                  the OpenMP region over orbitals and shells that calls the kernels below
!   LK_Screen      screening of orbital k: Y(l)[k], shell maxima MLk, sorted significant shells
!                  (one MO set, or two: the pair screening of a kappa-rotated set, MCLR)
!   LK_MOtr        half transformation La,J[k] = sum_b L(aJ,b) C(b)[k] of one orbital (DGEMV)
!   LK_MOtr_Batch  the same for all orbitals of shell a at once (DGEMM; any lSym, kSym)
!   LK_Exch        exchange of one orbital: K(a,b) = K(a,b) + fX sum_J L(a,J)[k] L(b,J)[k]
!   LK_Exch_Batch  the same for shell row a, summed over all orbitals (DGEMM; any lSym, kSym);
!                  triangular (one set) or square K blocks (KSq, non-symmetric K of two sets)
!   LK_XVec_IO     the set-1 vectors of a batch to or from a unit, one record (MCLR's LuIChoVec cache)
!   LK_Act_Tr1     first half transformation of the batch to one set of active orbitals
!
! All state is passed in W (type LK_Work_Type): the members are pointers to the caller's arrays
! (with their bounds), set by the caller before each parallel region and only read through W
! here; the kernels write through the pointers into the parts given in each routine's header.
! The caller owns all arrays; W must not be used after they are deallocated.
!
! Layouts of the shared arrays (as set up in Fock_Build_LK):
!   LabBig, LabP(iaSh,slot)  half-transformed vectors L(a,J)[k] of shell iaSh; slot = orbital jK
!                  (batched path: per shell an n1 x nO block at LabBig(iOffLab(iaSh)+1),
!                  n1 = nBasSh(lSym,iaSh)*JNUM) or thread iThr (per-orbital path)
!   KeepL(iaSh,slot,set)  .false. if L(a,J)[k] of shell iaSh is identically zero
!   InL(iaSh,jK,set), MLs(iaSh,jK,set)  shell iaSh significant for orbital jK, its maximum (batched)
!   FaaB(iaSh,jK)  max_a sum_J L(a,J)[k]**2 (batched exchange screening, one set)
!   Indx(0:nShell,k,set)  number and list of significant shells of orbital k (sorted by MLk)
!   Ylk(:,k,set), MLk(:,k,set), SumAClk(:,k,set)  per orbital k and MO set
!   CutV(jK,set)   per-orbital vector cut from LK_ThrV (UseCut, batched)
!   With two sets the set-2 blocks of LabBig follow those of set 1 at offset nLD.
!   AbsC, Fia, Faa (:,iThr), tThr(2,3,iThr)  per-thread scratch and timings
!***********************************************************************

module Cho_LK_Kernels

use Cholesky, only: nBas, nBasSh, nnBstRSh, nShell, nSym
use Cholesky_Structures, only: L_Full_Type
use Data_Structures, only: DSBA_Type, SBA_Type, V1
use Symmetry_Info, only: Mul
use Index_Functions, only: iTri
#ifdef _OPENMP
use omp_lib, only: omp_get_thread_num
#endif
use BLAS_wrappers, only: ddot_, dgemm_, dgemv_
use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Zero, One
use Definitions, only: wp, iwp

implicit none
private

! state shared by the LK kernels for one density and symmetry block; see the module header
type LK_Work_Type
  integer(kind=iwp) :: kSym = 0                   ! symmetry of the orbitals
  integer(kind=iwp) :: lSym = 0                   ! symmetry of the AO index kept, Mul(jSym,kSym)
  integer(kind=iwp) :: jSym = 0                   ! symmetry of the vectors
  integer(kind=iwp) :: iLoc = 0                   ! location of the reduced set in core
  integer(kind=iwp) :: JNUM = 0                   ! number of vectors in the batch
  integer(kind=iwp) :: kOffK = 0                  ! offset of the orbitals of kSym in Ylk, MLk, Indx, SumAClk
  integer(kind=iwp) :: nO = 0                     ! number of orbitals of symmetry kSym
  integer(kind=iwp) :: MxBasSh = 0                ! maximum number of functions in a shell
  integer(kind=iwp) :: MaxRedT = 0                ! number of reduced-set elements (exchange threshold)
  integer(kind=iwp) :: nSet = 1                   ! MO sets: 1 (C) or 2 (C and C2, K = fX sum L[C2] L[C]^T)
  integer(kind=iwp) :: nLD = 0                    ! batched path: offset of set 2 in LabBig (nBas(lSym)*JNUM*nO)
  integer(kind=iwp) :: nnO = 0                    ! UseCut: number of orbitals of a set, all symmetries (LK_ThrV)
  integer(kind=iwp) :: NumVT = 0                  ! UseCut: number of vectors, all symmetries and nodes (LK_ThrV)
  real(kind=wp) :: tau = Zero                     ! LK screening threshold
  real(kind=wp) :: xtau = Zero                    ! threshold of the non-exact shell bound (set 1)
  real(kind=wp) :: xtau2 = Zero                   ! threshold of the shell bound of set 2 (nSet = 2)
  real(kind=wp) :: thrv = Zero                    ! vector screening threshold (UseCut = .false.)
  real(kind=wp) :: fX = Zero                      ! exchange factor (sign included)
  logical(kind=iwp) :: ExactBound = .true.        ! exact (SCF) or non-exact (CASSCF) shell bound (nSet = 1)
  logical(kind=iwp) :: KSq = .false.              ! K in square shell-pair blocks (all (a,b); nnBfShp over nShell**2)
  logical(kind=iwp) :: UseCut = .false.           ! vector cut per orbital and set from LK_ThrV (CutV) instead of thrv
  logical(kind=iwp) :: SkipSet1 = .false.         ! the set-1 vectors come from a cache (LK_XVec_IO): KeepL only
  logical(kind=iwp) :: FullSet1 = .false.         ! the set-1 vectors for all orbitals and shells, without b-cut (cache)
  real(kind=wp), contiguous, pointer :: C(:,:) => null()      ! orbitals C(b,k) of symmetry kSym, nBas(kSym) x nO (set 1)
  real(kind=wp), contiguous, pointer :: C2(:,:) => null()     ! orbitals of set 2 (nSet = 2), same shape
  real(kind=wp), contiguous, pointer :: K(:) => null()        ! exchange output, symmetry block lSym (shell-pair blocked)
  real(kind=wp), contiguous, pointer :: DiaH(:,:) => null()   ! sqrt of the diagonals, block (lSym,kSym)
  real(kind=wp), contiguous, pointer :: LabBig(:) => null()   ! storage of the half-transformed vectors
  real(kind=wp), contiguous, pointer :: AbsC(:,:) => null(), CutV(:,:) => null(), Faa(:,:) => null(), FaaB(:,:) => null(), &
                                        Fia(:,:) => null(), MLk(:,:,:) => null(), MLs(:,:,:) => null(), SumAClk(:,:,:) => null(), &
                                        SvShp(:,:) => null(), tThr(:,:,:) => null(), Ylk(:,:,:) => null()
  integer(kind=iwp), contiguous, pointer :: Indx(:,:,:) => null(), iOffLab(:) => null(), iShp_rs(:) => null(), &
                                            kOffSh(:,:) => null(), nnBfShp(:,:) => null()
  logical(kind=iwp), contiguous, pointer :: InL(:,:,:) => null(), KeepL(:,:,:) => null()
  type(V1), contiguous, pointer :: LabP(:,:) => null()        ! slots of the half-transformed vectors in LabBig
  integer(kind=iwp), contiguous, pointer :: ThrI(:,:) => null() ! per-thread scratch of the batched kernels, (>= nO,0:nThr-1)
  real(kind=wp), contiguous, pointer :: ThrR(:,:) => null()  ! the same, (>= LK_Thr_Size,0:nThr-1)
  type(L_Full_Type), pointer :: L_Full => null()  ! the vectors of the batch, shell-pair blocked
end type LK_Work_Type

! mma_allocate/mma_deallocate for the LabP slot table, type(V1) 2D (template at the end)
interface mma_allocate
  module procedure :: v1_mma_allo_2D, v1_mma_allo_2D_lim
end interface
interface mma_deallocate
  module procedure :: v1_mma_free_2D
end interface

public :: LK_Act_Tr1, LK_Act_Vecs, LK_Exch, LK_Exch_Batch, LK_Exch_Block, LK_MOtr, LK_MOtr_Batch, LK_Screen, LK_Thr_Size, LK_ThrV, &
          LK_Work_Block, LK_Work_Check, LK_Work_Init, LK_Work_Type, LK_XVec_IO, mma_allocate, mma_deallocate

contains

!***********************************************************************
function LK_ThrV(tau,nnO,NumVT,MOther)
! Screening threshold of the vector MO transformation La,J[k] = sum_b L(ab,J) C(b)[k] for one
! orbital k: the term of shell pair (a,b) is skipped if SumAClk(b,k)*SvShp(ab) < LK_ThrV. A skipped
! term changes La,J[k] by at most d, d**2 <= SumAClk(b,k)*SvShp(ab) (SvShp: largest over the
! vectors J), and so the exchange K(a,c) = sum_Jk La,J[k] Lc,J[k]' (' = the other orbital set,
! the same set for a symmetric density) by at most sqrt(NumVT*LK_ThrV)*||Lc[k]'|| per orbital
! (Cauchy-Schwarz over the NumVT vectors J), with ||Lc[k]'|| <= MOther, the largest Schwarz bound
! MLk(1,k) of the other set. Requiring the sum over the nnO orbitals to stay below tau gives
! LK_ThrV = tau**2/(NumVT*(nnO*MOther)**2); huge if MOther = 0 (K gets nothing from orbital k).
! Several skipped shells b of the same a add up; as in the other LK bounds this is not included.
! tau is the LK exchange threshold LKThr*dmpk/nnO (dmpk limited by |kappa| for the one-index
! transformed set).
!   tau (in)    LK exchange threshold (LKThr*dmpk/nnO);  nnO (in) number of orbitals k
!   NumVT (in)  total number of vectors;           MOther (in) as above

  real(kind=wp) :: LK_ThrV
  real(kind=wp), intent(in) :: tau, MOther
  integer(kind=iwp), intent(in) :: nnO, NumVT

  if (MOther > Zero) then
    LK_ThrV = (tau/(real(max(1,nnO),kind=wp)*MOther))**2/real(max(1,NumVT),kind=wp)
  else
    LK_ThrV = huge(One)
  end if

end function LK_ThrV

!***********************************************************************
function LK_Thr_Size(MxBasSh,JNUM,nO)
! Words of real per-thread scratch (ThrR, one column per thread) of LK_MOtr_Batch (Cg(MxBasSh,nO)
! and Tg(n1,nO), n1 <= MxBasSh*JNUM) and LK_Exch_Batch (Ag and Bg, each <= MxBasSh*JNUM*nO) for a
! batch of JNUM >= 1 vectors and at most nO orbitals per symmetry.

  integer(kind=iwp) :: LK_Thr_Size
  integer(kind=iwp), intent(in) :: MxBasSh, JNUM, nO

  LK_Thr_Size = max(2*MxBasSh*max(JNUM,1)*nO,1)

end function LK_Thr_Size

subroutine LK_Screen(W,jK,iThr)
! LK screening setup for orbital jK (symmetry kSym) of each MO set: Ylk, MLk and the sorted list
! Indx of significant shells. Thread safe for distinct jK and iThr.
! One set: the significant shells by W%ExactBound (exact: MLk(l)*MLk(1) >= tau, else MLk(l) >= xtau).
! Two sets (C, C2; MCLR's kappa-rotated set, the pair screening of CHO_LK_RASSI_X):
! set 2 is sorted with the bound MLk >= xtau2; set 1 has its maximum first and, only if set 2 has
! significant shells, is sorted with MLk >= xtau (its first shell always counts then).
! Writes through W: AbsC(:,iThr), tThr(:,1,iThr), column jK+kOffK of Ylk, MLk and Indx (all sets).

  type(LK_Work_Type), intent(in) :: W
  integer(kind=iwp), intent(in) :: jK, iThr
  integer(kind=iwp) :: ibs, ik, iml, iSet, ish, iTmp, jK_a, jml, jmlmax, n1, n2, numSh, numSh2
  real(kind=wp) :: TCS1, TCS2, TWS1, TWS2, xTmp, YMax, YshMax
  logical(kind=iwp) :: Signif
  character :: Mode

  jK_a = jK+W%kOffK

  call CWTIME(TCS1,TWS1)
  !--------------------------------------------------------------
  ! Setup the screening
  !--------------------------------------------------------------
  do iSet=1,W%nSet

    if (iSet == 1) then
      do ik=1,nBas(W%kSym)
        W%AbsC(ik,iThr) = abs(W%C(ik,jK))
      end do
    else
      do ik=1,nBas(W%kSym)
        W%AbsC(ik,iThr) = abs(W%C2(ik,jK))
      end do
    end if

    if (W%lSym >= W%kSym) then
      !-----------------------------------------------------------
      ! Y(l)[k] = sum_n  DH(l,n) * |C(n)[k]|
      !===========================================================
      Mode = 'N'
      n1 = nBas(W%lSym)
      n2 = nBas(W%kSym)

    else
      !-----------------------------------------------------------
      ! Y(l)[k] = sum_n  DH(n,l) * |C(n)[k]|
      !===========================================================
      Mode = 'T'
      n1 = nBas(W%kSym)
      n2 = nBas(W%lSym)

    end if

    if (n1 > 0) call DGEMV_(Mode,n1,n2,ONE,W%DiaH,n1,W%AbsC(:,iThr),1,ZERO,W%Ylk(:,jK_a,iSet),1)

    ! List the shells present in Y(l)[k] by the largest element
    do ish=1,nShell
      YshMax = zero
      do ibs=1,nBasSh(W%lSym,ish)
        YshMax = max(YshMax,W%Ylk(W%kOffSh(ish,W%lSym)+ibs,jK_a,iSet))
      end do
      W%MLk(ish,jK_a,iSet) = YshMax
    end do

    do ish=1,nShell
      W%Indx(ish,jK_a,iSet) = ish
    end do

  end do

  if (W%nSet == 1) then

    ! Sort the list ML[k]
    numSh = 0 ! # of significant shells
    jml = 1
    do while (jml <= nShell)

      call LK_Sort_Step(W,jK_a,1,jml)

      ! W%ExactBound: exact bound (quadratic scaling of the MO transformation; SCF, tbp may 2013);
      ! else a non-exact bound for the exchange matrix (CASSCF): the positive definiteness of the
      ! exchange matrix combined with the structure of the density matrix makes it acceptable and
      ! likely to be almost exact for what concerns the exchange energy
      if (W%ExactBound) then
        Signif = (W%MLk(jml,jK_a,1)*W%MLk(1,jK_a,1) >= W%tau)
      else
        Signif = (W%MLk(jml,jK_a,1) >= W%xtau)
      end if
      if (Signif) then
        numSh = numSh+1
      else
        jml = nShell  ! exit the loop
      end if

      jml = jml+1

    end do

    W%Indx(0,jk_a,1) = numSh

  else

    ! the maximum of set 1 first (the reference)
    YMax = W%MLk(1,jK_a,1)
    jmlmax = 1
    do iml=2,nShell
      if (W%MLk(iml,jK_a,1) > YMax) then
        YMax = W%MLk(iml,jK_a,1)
        jmlmax = iml
      end if
    end do
    if (jmlmax /= 1) then ! swap positions
      xTmp = W%MLk(1,jK_a,1)
      iTmp = W%Indx(1,jk_a,1)
      W%MLk(1,jK_a,1) = YMax
      W%Indx(1,jk_a,1) = W%Indx(jmlmax,jk_a,1)
      W%MLk(jmlmax,jK_a,1) = xTmp
      W%Indx(jmlmax,jk_a,1) = iTmp
    end if

    ! set 2: exact bounds (quadratic scaling of the MO transformation); in true RASSI the exchange
    ! matrix is not positive definite
    numSh2 = 0
    jml = 1
    do while (jml <= nShell)
      call LK_Sort_Step(W,jK_a,2,jml)
      if (W%MLk(jml,jK_a,2) >= W%xtau2) then
        numSh2 = numSh2+1
      else
        jml = nShell ! exit the loop
      end if
      jml = jml+1
    end do
    W%Indx(0,jk_a,2) = numSh2

    ! set 1, only if set 2 has significant shells
    numSh = 0
    if (numSh2 > 0) then
      numSh = 1
      jml = 2 ! the 1st element has already been treated
      do while (jml <= nShell)
        call LK_Sort_Step(W,jK_a,1,jml)
        if (W%MLk(jml,jK_a,1) >= W%xtau) then
          numSh = numSh+1
        else
          jml = nShell ! exit the loop
        end if
        jml = jml+1
      end do
    end if
    W%Indx(0,jk_a,1) = numSh

  end if

  call CWTIME(TCS2,TWS2)
  W%tThr(1,1,iThr) = W%tThr(1,1,iThr)+(TCS2-TCS1)
  W%tThr(2,1,iThr) = W%tThr(2,1,iThr)+(TWS2-TWS1)
  !------------------------------------------------------------------

end subroutine LK_Screen

subroutine LK_Sort_Step(W,jK_a,iSet,jml)
! One step of the selection sort of the shell list of orbital jK_a and set iSet by MLk: the
! largest of positions jml..nShell is swapped into position jml (MLk and Indx).
! Writes through W: MLk(jml:,jK_a,iSet), Indx(jml:,jK_a,iSet).

  type(LK_Work_Type), intent(in) :: W
  integer(kind=iwp), intent(in) :: jK_a, iSet, jml
  integer(kind=iwp) :: iml, iTmp, jmlmax
  real(kind=wp) :: xTmp, YMax

  YMax = W%MLk(jml,jK_a,iSet)
  jmlmax = jml

  do iml=jml+1,nShell ! get the max
    if (W%MLk(iml,jK_a,iSet) > YMax) then
      YMax = W%MLk(iml,jK_a,iSet)
      jmlmax = iml
    end if
  end do

  if (jmlmax /= jml) then ! swap positions
    xTmp = W%MLk(jml,jK_a,iSet)
    iTmp = W%Indx(jml,jK_a,iSet)
    W%MLk(jml,jK_a,iSet) = YMax
    W%Indx(jml,jK_a,iSet) = W%Indx(jmlmax,jK_a,iSet)
    W%MLk(jmlmax,jK_a,iSet) = xTmp
    W%Indx(jmlmax,jK_a,iSet) = iTmp
  end if

end subroutine LK_Sort_Step

subroutine LK_MOtr(W,jK,iThr,iSl)
! Half-transformed vectors La,J[k] of orbital jK, one DGEMV per shell pair, stored in Lab slot
! iSl (any layout of LabP). Thread-safe for distinct iSl.
! Writes through W: LabP(:,iSl)%A, KeepL(:,iSl), tThr(:,2,iThr).

  type(LK_Work_Type), intent(in) :: W
  integer(kind=iwp), intent(in) :: jK, iThr, iSl
  integer(kind=iwp) :: i1, iaSh, ibcount, ibSh, iOffShb, iSh, iShp, jK_a, n1, n2
  real(kind=wp) :: TCT1, TCT2, TWT1, TWT2
  character :: Mode

  jK_a = jK+W%kOffK

  do iSh=1,nShell
    if (associated(W%LabP(iSh,iSl)%A)) W%LabP(iSh,iSl)%A(:) = Zero
  end do

  ! Transform vectors for shells in the list ML[k]
  !
  ! Screening based on the Frobenius norm: sqrt(sum_ij  A(i,j)^2)
  !
  !   || La,J[k] ||  <=  || Lab,J || * || Cb[k] ||

  call CWTIME(TCT1,TWT1)

  do iSh=1,W%Indx(0,jk_a,1)

    iaSh = W%Indx(iSh,jK_a,1)

    W%KeepL(iaSh,iSl,1) = .true.

    ibcount = 0

    do ibSh=1,nShell

      iOffShb = W%kOffSh(ibSh,W%kSym)

      iShp = iTri(iaSh,ibSh)

      if (W%iShp_rs(iShp) <= 0) cycle

      if ((nnBstRSh(W%jSym,W%iShp_rs(iShp),W%iLoc)*nBasSh(W%lSym,iaSh)*nBasSh(W%kSym,ibSh) > 0) .and. &
          (sqrt(abs(W%SumAClk(ibSh,jK_a,1)*W%SvShp(W%iShp_rs(iShp),1))) >= W%thrv)) then

        ibcount = ibcount+1

        if (W%lSym >= W%kSym) then

          i1 = 1
          if (iaSh < ibSh) i1 = 2

          ! LaJ,[k] = sum_b  L(aJ,b) * C(b)[k]
          ! ----------------------------------
          Mode = 'N'
          n1 = nBasSh(W%lSym,iaSh)*W%JNUM
          n2 = nBasSh(W%kSym,ibSh)

          call DGEMV_(Mode,n1,n2,ONE,W%L_Full%SPB(W%lSym,W%iShp_rs(iShp),i1)%A21,n1,W%C(iOffShb+1:,jK),1, &
                      ONE,W%LabP(iaSh,iSl)%A,1)

        else ! lSym < kSym

          i1 = 1
          if (ibSh < iaSh) i1 = 2

          ! LJa,[k] = sum_b  L(b,Ja) * C(b)[k]
          ! ----------------------------------
          Mode = 'T'
          n1 = nBasSh(W%kSym,ibSh)
          n2 = W%JNUM*nBasSh(W%lSym,iaSh)

          call DGEMV_(Mode,n1,n2,ONE,W%L_Full%SPB(W%kSym,W%iShp_rs(iShp),i1)%A12,n1,W%C(iOffShb+1:,jK),1, &
                      ONE,W%LabP(iaSh,iSl)%A,1)

        end if

      end if

    end do

    ! The following re-assignement is used later on to check if the
    ! iaSh vector LaJ[k] can be neglected because identically zero

    if (ibcount == 0) W%KeepL(iaSh,iSl,1) = .false.

  end do

  call CWTIME(TCT2,TWT2)
  W%tThr(1,2,iThr) = W%tThr(1,2,iThr)+(TCT2-TCT1)
  W%tThr(2,2,iThr) = W%tThr(2,2,iThr)+(TWT2-TWT1)

end subroutine LK_MOtr

subroutine LK_MOtr_Batch(W,iaSh,iThr,nLB,LabBig)
! Half-transformed vectors La,J[k] of shell iaSh for all orbitals k at once (always in the layout
! a fastest; for lSym < kSym transposed from the vectors stored as L(b,J,a)) and
! each MO set: one DGEMM per shell pair (iaSh,ibSh) over the orbitals that pass the same screening
! as in LK_MOtr (UseCut: the cut CutV(k,set) from LK_ThrV, else thrv). Result in the n1 x nO block
! of set iSet at (iSet-1)*nLD+iOffLab(iaSh) of LabBig (LabP(iaSh,k) for set 1). With SkipSet1 the
! set-1 vectors are not computed (they are read by LK_XVec_IO), only their flags KeepL are set.
! With FullSet1 the set-1 vectors are computed for all orbitals and all contributing b (no shell
! list, no cut): the uncut vectors of the cache.
! One set: also Faa,[k] = max_a sum_J (LaJ[k])**2 in FaaB (exchange screening).
! Thread-safe for distinct iaSh.
! LabBig (nLB = size(W%LabBig)) is W%LabBig, passed explicit-shape by LK_Exch_Run (see there).
! Writes: the LabBig blocks of shell iaSh; through W: KeepL(iaSh,:,:), FaaB(iaSh,:), tThr(:,2,iThr).

  type(LK_Work_Type), intent(inout) :: W
  integer(kind=iwp), intent(in) :: iaSh, iThr, nLB
  real(kind=wp), target, intent(inout) :: LabBig(nLB)
  integer(kind=iwp) :: iSet, j, jK, k, lC, n1, na, nO
  real(kind=wp) :: TCT1, TCT2, TWT1, TWT2

  call CWTIME(TCT1,TWT1)

  nO = W%nO
  n1 = nBasSh(W%lSym,iaSh)*W%JNUM
  W%KeepL(iaSh,1:nO,1:W%nSet) = .false.
  if (n1 == 0) return

  ! the orbitals of each set and the scratch kS, Cg(MxBasSh,nO), Tg(n1,nO) (the thread's column of
  ! ThrI/ThrR) are passed as explicit-shape arguments (no pointer to W%C/W%C2: classic ifort
  ! rejects a contiguous pointer assigned to them, #8378/#8371)
  lC = W%MxBasSh*nO
  do iSet=1,W%nSet
    if (iSet == 1) then
      call LK_MOtr_Set(W,iaSh,iSet,W%C,n1,nO,W%ThrI(1:nO,iThr),W%ThrR(1:lC,iThr),W%ThrR(lC+1:lC+n1*nO,iThr),nLB,LabBig)
    else
      call LK_MOtr_Set(W,iaSh,iSet,W%C2,n1,nO,W%ThrI(1:nO,iThr),W%ThrR(1:lC,iThr),W%ThrR(lC+1:lC+n1*nO,iThr),nLB,LabBig)
    end if
  end do

  if (W%nSet == 1) then
    ! Faa,[k] = max_a sum_J  (LaJ[k])**2  (for the exchange screening)
    na = nBasSh(W%lSym,iaSh)
    do jK=1,nO
      W%FaaB(iaSh,jK) = Zero
      if (.not. W%KeepL(iaSh,jK,1)) cycle
      k = W%iOffLab(iaSh)+(jK-1)*n1
      do j=1,na
        W%FaaB(iaSh,jK) = max(W%FaaB(iaSh,jK),sum(LabBig(k+j:k+n1:na)**2))
      end do
    end do
  end if

  call CWTIME(TCT2,TWT2)
  W%tThr(1,2,iThr) = W%tThr(1,2,iThr)+(TCT2-TCT1)
  W%tThr(2,2,iThr) = W%tThr(2,2,iThr)+(TWT2-TWT1)

end subroutine LK_MOtr_Batch

subroutine LK_MOtr_Set(W,iaSh,iSet,C,n1,nO,kS,Cg,Tg,nLB,LabBig)
! The half-transformed vectors of shell iaSh for MO set iSet with the orbitals C (= W%C or W%C2),
! the body of LK_MOtr_Batch for one set (see there); kS, Cg, Tg are the caller's scratch.
! Thread-safe for distinct iaSh. Writes: the LabBig block of (iaSh, iSet); through W: KeepL(iaSh,:,iSet).

  type(LK_Work_Type), intent(inout) :: W
  integer(kind=iwp), intent(in) :: iaSh, iSet, n1, nO, nLB
  real(kind=wp), intent(in) :: C(nBas(W%kSym),nO)
  integer(kind=iwp), intent(out) :: kS(nO)
  real(kind=wp), intent(out) :: Cg(W%MxBasSh,nO), Tg(n1,nO)
  real(kind=wp), target, intent(inout) :: LabBig(nLB)
  integer(kind=iwp) :: i1, ibSh, iJ, iOffShb, iShp, j, jK, jK_a, k, kk, na, nb, nS
  logical(kind=iwp) :: Contrib, Full

  kk = (iSet-1)*W%nLD+W%iOffLab(iaSh)
  LabBig(kk+1:kk+n1*nO) = Zero
  Full = W%FullSet1 .and. (iSet == 1)
  if (.not. (Full .or. any(W%InL(iaSh,1:nO,iSet)))) return

  do ibSh=1,nShell

    iShp = iTri(iaSh,ibSh)
    if (W%iShp_rs(iShp) <= 0) cycle
    nb = nBasSh(W%kSym,ibSh)
    if (nnBstRSh(W%jSym,W%iShp_rs(iShp),W%iLoc)*nb <= 0) cycle

    ! orbitals for which this shell pair contributes (same test as LK_MOtr)
    nS = 0
    do jK=1,nO
      if (Full) then
        nS = nS+1
        kS(nS) = jK
        cycle
      end if
      if (.not. W%InL(iaSh,jK,iSet)) cycle
      jK_a = jK+W%kOffK
      if (W%UseCut) then
        Contrib = (abs(W%SumAClk(ibSh,jK_a,iSet)*W%SvShp(W%iShp_rs(iShp),1)) >= W%CutV(jK,iSet))
      else
        Contrib = (sqrt(abs(W%SumAClk(ibSh,jK_a,iSet)*W%SvShp(W%iShp_rs(iShp),1))) >= W%thrv)
      end if
      if (Contrib) then
        nS = nS+1
        kS(nS) = jK
      end if
    end do
    if (nS == 0) cycle
    do j=1,nS
      W%KeepL(iaSh,kS(j),iSet) = .true.
    end do
    if (W%SkipSet1 .and. (iSet == 1)) cycle ! read by LK_XVec_IO

    iOffShb = W%kOffSh(ibSh,W%kSym)

    if (W%lSym < W%kSym) then
      ! the vectors of this symmetry pair are stored as L(b,J,a) (block of kSym, see LK_MOtr):
      ! LJa,[k] = sum_b  L(b,Ja) * C(b)[k] into Tg (J fastest), added to LabBig as La,J[k]
      i1 = 1
      if (ibSh < iaSh) i1 = 2
      na = nBasSh(W%lSym,iaSh)
      do j=1,nS
        Cg(1:nb,j) = C(iOffShb+1:iOffShb+nb,kS(j))
      end do
      call DGEMM_('T','N',n1,nS,nb,ONE,W%L_Full%SPB(W%kSym,W%iShp_rs(iShp),i1)%A12,nb,Cg,W%MxBasSh,ZERO,Tg,n1)
      do j=1,nS
        k = kk+(kS(j)-1)*n1
        do iJ=1,W%JNUM
          LabBig(k+(iJ-1)*na+1:k+iJ*na) = LabBig(k+(iJ-1)*na+1:k+iJ*na)+Tg(iJ:n1:W%JNUM,j)
        end do
      end do
      cycle
    end if

    i1 = 1
    if (iaSh < ibSh) i1 = 2

    ! LaJ,[k] = sum_b  L(aJ,b) * C(b)[k]
    ! (C by its first element and leading dimension: a section of its rows would be copied)
    if (nS == nO) then
      call DGEMM_('N','N',n1,nO,nb,ONE,W%L_Full%SPB(W%lSym,W%iShp_rs(iShp),i1)%A21,n1,C(iOffShb+1,1),nBas(W%kSym),ONE, &
                  LabBig(kk+1:),n1)
    else
      do j=1,nS
        Cg(1:nb,j) = C(iOffShb+1:iOffShb+nb,kS(j))
      end do
      call DGEMM_('N','N',n1,nS,nb,ONE,W%L_Full%SPB(W%lSym,W%iShp_rs(iShp),i1)%A21,n1,Cg,W%MxBasSh,ZERO,Tg,n1)
      do j=1,nS
        k = kk+(kS(j)-1)*n1
        LabBig(k+1:k+n1) = LabBig(k+1:k+n1)+Tg(:,j)
      end do
    end if

  end do

end subroutine LK_MOtr_Set

subroutine LK_Exch_Batch(W,iaSh,iThr,nK,K,nLB,LabBig)
! Exchange contributions K(a,b) for the shell pairs (iaSh,ibSh), summed over all orbitals k that
! pass the same screening as in LK_Exch, as one DGEMM with inner dimension JNUM*nk:
!   K(a,b) = K(a,b) + fX * sum_kJ  L(a,J)[k; set nSet] * L(b,J)[k; set 1]
! KSq = .false.: ibSh <= iaSh, triangular diagonal blocks (DGEMM_Tri; one set, symmetric K);
! KSq = .true.: all ibSh, square blocks at nnBfShp(nShell*(iaSh-1)+ibSh) (non-symmetric K; the
! diagonal-element estimate Faa is used only with one set: it is not valid for a kappa-rotated set).
! Thread-safe for distinct iaSh (writes only the K blocks of row iaSh); the scratch is the
! thread's column of ThrI/ThrR (LK_Exch_Row).
! K (nK) and LabBig (nLB) are W%K and W%LabBig, passed explicit-shape by LK_Exch_Run (see there).
! Writes: the K blocks (iaSh,:); through W: tThr(:,3,iThr).

  type(LK_Work_Type), intent(inout) :: W
  integer(kind=iwp), intent(in) :: iaSh, iThr, nK, nLB
  real(kind=wp), target, intent(inout) :: K(nK)
  real(kind=wp), target, intent(in) :: LabBig(nLB)
  integer(kind=iwp) :: kD, lA, na, nO
  real(kind=wp) :: TCX1, TCX2, TWX1, TWX2

  nO = W%nO
  na = nBasSh(W%lSym,iaSh)
  if (na == 0) return
  kD = W%nSet ! the set of the first index (1: one set)
  if (.not. any(W%InL(iaSh,1:nO,1) .and. W%KeepL(iaSh,1:nO,kD))) return

  call CWTIME(TCX1,TWX1)

  lA = na*W%JNUM*nO
  call LK_Exch_Row(W,iaSh,na,nO,kD,W%ThrI(1:nO,iThr),W%ThrR(1:lA,iThr),W%ThrR(lA+1:lA+W%MxBasSh*W%JNUM*nO,iThr),nK,K,nLB, &
                   LabBig)

  call CWTIME(TCX2,TWX2)
  W%tThr(1,3,iThr) = W%tThr(1,3,iThr)+(TCX2-TCX1)
  W%tThr(2,3,iThr) = W%tThr(2,3,iThr)+(TWX2-TWX1)

end subroutine LK_Exch_Batch

subroutine LK_Exch_Row(W,iaSh,na,nO,kD,kS,Ag,Bg,nK,K,nLB,LabBig)
! The body of LK_Exch_Batch (see there) for shell iaSh (na functions), first-index set kD; kS, Ag,
! Bg are the caller's scratch; K, LabBig as in LK_Exch_Batch. Thread-safe for distinct iaSh.
! Writes: the K blocks (iaSh,:).

  type(LK_Work_Type), intent(inout) :: W
  integer(kind=iwp), intent(in) :: iaSh, na, nO, kD, nK, nLB
  integer(kind=iwp), intent(out) :: kS(nO)
  real(kind=wp), intent(out) :: Ag(na*W%JNUM*nO), Bg(W%MxBasSh*W%JNUM*nO)
  real(kind=wp), target, intent(inout) :: K(nK)
  real(kind=wp), target, intent(in) :: LabBig(nLB)
  integer(kind=iwp) :: ibSh, ibShE, iOffAB, j, jK, kA, kA0, kB, kB0, nb, nS
  real(kind=wp) :: xFab
  logical(kind=iwp) :: Tri

  kA0 = (kD-1)*W%nLD+W%iOffLab(iaSh)
  ibShE = iaSh
  if (W%KSq) ibShE = nShell

  do ibSh=1,ibShE

    nb = nBasSh(W%lSym,ibSh)
    if (nb == 0) cycle
    kB0 = W%iOffLab(ibSh)

    nS = 0
    do jK=1,nO
      if (.not. (W%InL(iaSh,jK,1) .and. W%InL(ibSh,jK,kD))) cycle
      if (.not. (W%KeepL(iaSh,jK,kD) .and. W%KeepL(ibSh,jK,1))) cycle
      if (W%MLs(iaSh,jK,1)*W%MLs(ibSh,jK,kD) < W%tau) cycle
      if (W%nSet == 1) then
        xFab = sqrt(abs(W%FaaB(iaSh,jK)*W%FaaB(ibSh,jK)))
        if (xFab < W%tau/W%MaxRedT) cycle
      end if
      nS = nS+1
      kS(nS) = jK
    end do
    if (nS == 0) cycle

    if (W%KSq) then
      iOffAB = W%nnBfShp(nShell*(iaSh-1)+ibSh,W%lSym)
    else
      iOffAB = W%nnBfShp(iTri(iaSh,ibSh),W%lSym)
    end if
    ! the diagonal block of the symmetric (one-set, triangular) K in triangular storage
    Tri = (.not. W%KSq) .and. (iaSh == ibSh)

    if (nS == nO) then
      if (Tri) then
        call DGEMM_Tri('N','T',na,na,W%JNUM*nO,W%fX,LabBig(kA0+1:),na,LabBig(kA0+1:),na,ONE,K(iOffAB+1:),na)
      else
        call DGEMM_('N','T',na,nb,W%JNUM*nO,W%fX,LabBig(kA0+1:),na,LabBig(kB0+1:),nb,ONE,K(iOffAB+1:),na)
      end if
    else
      do j=1,nS
        kA = kA0+(kS(j)-1)*na*W%JNUM
        Ag((j-1)*na*W%JNUM+1:j*na*W%JNUM) = LabBig(kA+1:kA+na*W%JNUM)
      end do
      if (Tri) then
        call DGEMM_Tri('N','T',na,na,W%JNUM*nS,W%fX,Ag,na,Ag,na,ONE,K(iOffAB+1:),na)
      else
        do j=1,nS
          kB = kB0+(kS(j)-1)*nb*W%JNUM
          Bg((j-1)*nb*W%JNUM+1:j*nb*W%JNUM) = LabBig(kB+1:kB+nb*W%JNUM)
        end do
        call DGEMM_('N','T',na,nb,W%JNUM*nS,W%fX,Ag,na,Bg,nb,ONE,K(iOffAB+1:),na)
      end if
    end if

  end do

end subroutine LK_Exch_Row

subroutine LK_XVec_IO(W,Lu,iAdr,DoRead,nLB,LabBig)
! Store (DoRead = .false.) or read the set-1 vectors La,J[k] of the batch on unit Lu as ONE record
! at iAdr (advanced): the whole set-1 block of LabBig, nLD = nBas(lSym)*JNUM*nO words, in the
! batched layout (per shell iaSh an n1 x nO block at iOffLab(iaSh)). Used with FullSet1, so that
! the record holds every (k, iaSh), uncut, independent of the screening (MCLR's LuIChoVec cache,
! amendment A2bis; the caller computes iAdr from the cache header). Serial.
! LabBig (nLB) is W%LabBig, passed explicit-shape by LK_Exch_Run (see there).
! Writes (read): the set-1 block of LabBig.

  type(LK_Work_Type), intent(in) :: W
  integer(kind=iwp), intent(in) :: Lu, nLB
  integer(kind=iwp), intent(inout) :: iAdr
  logical(kind=iwp), intent(in) :: DoRead
  real(kind=wp), target, intent(inout) :: LabBig(nLB)

  if (W%nLD < 1) return
  if (DoRead) then
    call DDAFILE(Lu,2,LabBig(1:W%nLD),W%nLD,iAdr)
  else
    call DDAFILE(Lu,1,LabBig(1:W%nLD),W%nLD,iAdr)
  end if

end subroutine LK_XVec_IO

subroutine LK_Exch(W,jK,iThr,iSl,KAcc)
! Exchange contribution of orbital jK from its half-transformed vectors in Lab slot iSl;
! K is accumulated in KAcc. Thread-safe for distinct (iThr,iSl).
! Writes through W: Fia(:,iThr), Faa(:,iThr), tThr(:,1,iThr), tThr(:,3,iThr) (and KAcc).

  type(LK_Work_Type), intent(in) :: W
  integer(kind=iwp), intent(in) :: jK, iThr, iSl
  real(kind=wp), intent(inout) :: KAcc(:)
  integer(kind=iwp) :: ia, iaSh, iaSkip, ibSh, ibSkip, Inc, iOffAB, iSh, iShp, jK_a, lSh, mSh, n1, n2, nBs
  real(kind=wp) :: TCS1, TCS2, TCX1, TCX2, Tmp, TWS1, TWS2, TWX1, TWX2, xFab
  character :: Mode, Mode2

  jK_a = jK+W%kOffK

  ! Prepare the J-screening

  call CWTIME(TCS1,TWS1)

  do iSh=1,W%Indx(0,jk_a,1)

    iaSh = W%Indx(iSh,jK_a,1)

    if (.not. W%KeepL(iaSh,iSl,1)) cycle

    if (W%lSym >= W%kSym) then

      ! Faa,[k] = sum_J  (LaJ[k])**2
      ! ------------------------------
      Inc = nBasSh(W%lSym,iaSh)
      n1 = 1

    else ! lSym < kSym

      ! Faa,[k] = sum_J  (LJa[k])**2
      ! -----------------------------
      Inc = 1
      n1 = W%JNUM

    end if

    Tmp = Zero
    do ia=1,nBasSh(W%lSym,iaSh)
      W%Fia(ia,iThr) = DDot_(W%JNUM,W%LabP(iaSh,iSl)%A(1+n1*(ia-1):),Inc,W%LabP(iaSh,iSl)%A(1+n1*(ia-1):),Inc)
      Tmp = max(abs(W%Fia(ia,iThr)),Tmp)
    end do

    W%Faa(iaSh,iThr) = Tmp

  end do

  call CWTIME(TCS2,TWS2)
  W%tThr(1,1,iThr) = W%tThr(1,1,iThr)+(TCS2-TCS1)
  W%tThr(2,1,iThr) = W%tThr(2,1,iThr)+(TWS2-TWS1)

  !--------------------------------------------------------
  ! Compute exchange matrix for the interacting shell pairs
  !--------------------------------------------------------

  call CWTIME(TCX1,TWX1)

  do lSh=1,W%Indx(0,jK_a,1)

    iaSh = W%Indx(lSh,jK_a,1)

    iaSkip = merge(1,0,W%KeepL(iaSh,iSl,1))

    mSh = 1

    do while (mSh <= W%Indx(0,jK_a,1))

      ibSh = W%Indx(mSh,jK_a,1)

      ibSkip = merge(1,0,W%KeepL(ibSh,iSl,1))

      iShp = iTri(iaSh,ibSh)

      iOffAB = W%nnBfShp(iShp,W%lSym)

      xFab = sqrt(abs(W%Faa(iaSh,iThr)*W%Faa(ibSh,iThr)))

      if (W%MLk(lSh,jK_a,1)*W%MLk(mSh,jK_a,1) < W%tau) then

        mSh = W%Indx(0,jK_a,1)  ! skip the rest

      else if ((iaSh == ibSh) .and. (xFab >= W%tau/W%MaxRedT) .and. (iaSkip == 1)) then

        if (W%lSym >= W%kSym) then

          ! F(a,b)[k] = F(a,b)[k] + fX * sum_J  L(a,J)[k] * L(b,J)[k]
          ! --------------------------------------------------------------
          Mode = 'N'
          Mode2 = 'T'
          n1 = nBasSh(W%lSym,iaSh)
          nBs = nBasSh(W%lSym,iaSh)

        else ! lSym < kSym

          ! F(a,b)[k] = F(a,b)[k] + fX * sum_J  L(J,a)[k] * L(J,b)[k]
          ! --------------------------------------------------------------
          Mode = 'T'
          Mode2 = 'N'
          n1 = W%JNUM
          nBs = nBasSh(W%lSym,iaSh)

        end if

        call DGEMM_Tri(Mode,Mode2,nBasSh(W%lSym,iaSh),nBasSh(W%lSym,ibSh),W%JNUM,W%fX,W%LabP(iaSh,iSl)%A,n1, &
                       W%LabP(ibSh,iSl)%A,n1,ONE,KAcc(iOffAB+1:),nBs)

      else if ((iaSh > ibSh) .and. (xFab >= W%tau/W%MaxRedT) .and. (iaSkip*ibSkip == 1)) then

        if (W%lSym >= W%kSym) then

          ! F(a,b)[k] = F(a,b)[k] + fX * sum_J  L(a,J)[k] * L(b,J)[k]
          ! --------------------------------------------------------------
          Mode = 'N'
          Mode2 = 'T'
          nBs = nBasSh(W%lSym,iaSh)
          n1 = nBasSh(W%lSym,iaSh)
          n2 = nBasSh(W%lSym,ibSh)

        else ! lSym < kSym

          ! F(a,b)[k] = F(a,b)[k] + fX * sum_J  L(J,a)[k] * L(J,b)[k]
          ! --------------------------------------------------------------
          Mode = 'T'
          Mode2 = 'N'
          n1 = W%JNUM
          n2 = W%JNUM
          nBs = nBasSh(W%lSym,iaSh)

        end if

        call DGEMM_(Mode,Mode2,nBasSh(W%lSym,iaSh),nBasSh(W%lSym,ibSh),W%JNUM,W%fX,W%LabP(iaSh,iSl)%A,n1, &
                    W%LabP(ibSh,iSl)%A,n2,ONE,KAcc(iOffAB+1:),nBs)

      end if

      mSh = mSh+1 ! update shell counter

    end do

  end do

  call CWTIME(TCX2,TWX2)
  W%tThr(1,3,iThr) = W%tThr(1,3,iThr)+(TCX2-TCX1)
  W%tThr(2,3,iThr) = W%tThr(2,3,iThr)+(TWX2-TWX1)

end subroutine LK_Exch

!***********************************************************************
subroutine LK_Work_Init(W,jSym,iLoc,JNUM,MxBasSh,MaxRedT,ExactBound,L_Full,LabBig,LabP,AbsC,CutV,Faa,FaaB,Fia,MLk,MLs,SumAClk, &
                        SvShp,tThr,Ylk,Indx,iOffLab,iShp_rs,kOffSh,nnBfShp,InL,KeepL,ThrI,ThrR)
! Points W to the arrays of the caller for one batch of JNUM vectors (symmetry jSym, reduced set
! at iLoc) and sets the batch scalars. The arrays are allocatable dummies so that W gets their
! bounds (e.g. AbsC(:,0:nThr-1), Indx(0:nShell,:,:)); all of them must have the target attribute
! in the caller, and W must not be used after they are deallocated. Layouts: see the module header;
! the last index of Ylk, MLk, SumAClk, Indx, InL, MLs, KeepL and the second of CutV is the MO set
! (1, or 1:2 for two sets). ThrI(>= nO,0:nThr-1) and ThrR(>= LK_Thr_Size(MxBasSh,JNUM,nO),0:nThr-1)
! are the per-thread scratch of LK_MOtr_Batch and LK_Exch_Batch (column iThr), allocated by the
! caller outside the parallel regions (mma_allocate is not thread safe).
!   W           (inout)  the work state
!   jSym, iLoc, JNUM, MxBasSh, MaxRedT (in)
!   ExactBound  (in)     exact (SCF) or non-exact (CASSCF) shell bound in LK_Screen (one set)
!   all others  (in, target)  the caller's arrays (written later by the kernels through W)

  type(LK_Work_Type), intent(inout) :: W
  integer(kind=iwp), intent(in) :: jSym, iLoc, JNUM, MxBasSh, MaxRedT
  logical(kind=iwp), intent(in) :: ExactBound
  type(L_Full_Type), target, intent(in) :: L_Full
  real(kind=wp), allocatable, target, intent(in) :: LabBig(:), AbsC(:,:), CutV(:,:), Faa(:,:), FaaB(:,:), Fia(:,:), MLk(:,:,:), &
                                                    MLs(:,:,:), SumAClk(:,:,:), SvShp(:,:), tThr(:,:,:), Ylk(:,:,:), ThrR(:,:)
  type(V1), allocatable, target, intent(in) :: LabP(:,:)
  integer(kind=iwp), allocatable, target, intent(in) :: Indx(:,:,:), iOffLab(:), iShp_rs(:), kOffSh(:,:), nnBfShp(:,:), ThrI(:,:)
  logical(kind=iwp), allocatable, target, intent(in) :: InL(:,:,:), KeepL(:,:,:)

  W%jSym = jSym
  W%iLoc = iLoc
  W%JNUM = JNUM
  W%MxBasSh = MxBasSh
  W%MaxRedT = MaxRedT
  W%ExactBound = ExactBound
  W%L_Full => L_Full
  W%LabBig => LabBig
  W%ThrI => ThrI
  W%ThrR => ThrR
  W%LabP => LabP
  W%AbsC => AbsC
  W%CutV => CutV
  W%Faa => Faa
  W%FaaB => FaaB
  W%Fia => Fia
  W%MLk => MLk
  W%MLs => MLs
  W%SumAClk => SumAClk
  W%SvShp => SvShp
  W%tThr => tThr
  W%Ylk => Ylk
  W%Indx => Indx
  W%iOffLab => iOffLab
  W%iShp_rs => iShp_rs
  W%kOffSh => kOffSh
  W%nnBfShp => nnBfShp
  W%InL => InL
  W%KeepL => KeepL

end subroutine LK_Work_Init

!***********************************************************************
subroutine LK_Work_Block(W,kSym,lSym,kOffK,nO,tau,xtau,thrv,fX,C,K,DiaH,C2,xtau2,KSq,nnO,NumVT,UseCut,SkipSet1,FullSet1)
! Sets the density and symmetry block of W: orbitals of symmetry kSym (nO of them, at offset
! kOffK in Ylk/MLk/Indx/SumAClk), AO index kept of symmetry lSym, thresholds, exchange factor
! fX (sign included), orbitals C(nBas(kSym),nO), output K (block lSym, shell-pair blocked) and
! DiaH(lSym,kSym) block of the square-rooted diagonals. C, K, DiaH (and C2) are the caller's
! contiguous arrays (TARGET; W keeps pointers to them until the next LK_Work_Block). Classic ifort 13
! does not see a contiguous pointer component (e.g. DSBA_Type%SB(i)%A2) as contiguous, and rejects it
! as the actual argument of a CONTIGUOUS dummy (#8378/#8372). The dummies here are therefore
! assumed-shape without CONTIGUOUS (never copied), and the pointers are set in LK_Work_Ptr and
! LK_Work_Ptr2 through explicit-shape dummies, as master passes these components. A contiguous
! actual argument is not copied, so the pointers stay associated with the caller's arrays after the
! return; the callers check that (LK_Work_Check).
! Optional (MCLR through Fock_Build; the defaults are the one-set, triangular case):
!   C2        second MO set (nSet = 2), xtau2 its shell-bound threshold
!   KSq       K in square shell-pair blocks (nnBfShp over nShell**2)
!   nnO, NumVT  both given: the per-orbital vector cut from LK_ThrV (UseCut) instead of thrv;
!   UseCut    (default .true.) .false. switches that cut off although nnO and NumVT are given
!   SkipSet1  the set-1 vectors come from a cache (LK_XVec_IO)
!   FullSet1  the set-1 vectors of all orbitals and shells without the b-cut (the content of the cache)

  type(LK_Work_Type), intent(inout) :: W
  integer(kind=iwp), intent(in) :: kSym, lSym, kOffK, nO
  real(kind=wp), intent(in) :: tau, xtau, thrv, fX
  real(kind=wp), target, intent(in) :: C(:,:), DiaH(:,:)
  real(kind=wp), target, intent(inout) :: K(:) ! written later, through W%K
  real(kind=wp), target, intent(in), optional :: C2(:,:)
  real(kind=wp), intent(in), optional :: xtau2
  logical(kind=iwp), intent(in), optional :: KSq, UseCut, SkipSet1, FullSet1
  integer(kind=iwp), intent(in), optional :: nnO, NumVT

  W%kSym = kSym
  W%lSym = lSym
  W%kOffK = kOffK
  W%nO = nO
  W%tau = tau
  W%xtau = xtau
  W%thrv = thrv
  W%fX = fX
  call LK_Work_Ptr(W,size(C,1,kind=iwp),size(C,2,kind=iwp),C,size(K,kind=iwp),K,size(DiaH,1,kind=iwp),size(DiaH,2,kind=iwp),DiaH)
  W%nSet = 1
  nullify(W%C2)
  W%xtau2 = Zero
  if (present(C2)) then
    W%nSet = 2
    call LK_Work_Ptr2(W,size(C2,1,kind=iwp),size(C2,2,kind=iwp),C2)
    if (present(xtau2)) W%xtau2 = xtau2
  end if
  W%KSq = .false.
  if (present(KSq)) W%KSq = KSq
  W%UseCut = present(nnO) .and. present(NumVT)
  if (present(UseCut)) W%UseCut = W%UseCut .and. UseCut
  W%nnO = 0
  W%NumVT = 0
  if (W%UseCut) then
    W%nnO = nnO
    W%NumVT = NumVT
  end if
  W%SkipSet1 = .false.
  if (present(SkipSet1)) W%SkipSet1 = SkipSet1
  W%FullSet1 = .false.
  if (present(FullSet1)) W%FullSet1 = FullSet1
  W%nLD = nBas(lSym)*W%JNUM*nO

end subroutine LK_Work_Block

!***********************************************************************
subroutine LK_Work_Ptr(W,n1C,n2C,C,nK,K,n1D,n2D,DiaH)
! Sets W%C, W%K and W%DiaH (LK_Work_Block). Explicit-shape TARGET dummies are simply contiguous.

  type(LK_Work_Type), intent(inout) :: W
  integer(kind=iwp), intent(in) :: n1C, n2C, nK, n1D, n2D
  real(kind=wp), target, intent(in) :: C(n1C,n2C), DiaH(n1D,n2D)
  real(kind=wp), target, intent(inout) :: K(nK)

  W%C => C
  W%K => K
  W%DiaH => DiaH

end subroutine LK_Work_Ptr

!***********************************************************************
subroutine LK_Work_Ptr2(W,n1C,n2C,C2)
! Sets W%C2 (LK_Work_Block, second MO set), as LK_Work_Ptr.

  type(LK_Work_Type), intent(inout) :: W
  integer(kind=iwp), intent(in) :: n1C, n2C
  real(kind=wp), target, intent(in) :: C2(n1C,n2C)

  W%C2 => C2

end subroutine LK_Work_Ptr2

!***********************************************************************
subroutine LK_Work_Check(W,C,K,DiaH,C2)
! Called right after LK_Work_Block with the same actual arguments: aborts unless W%C, W%K, W%DiaH
! (and W%C2) point at the caller's arrays, i.e. unless no copy-in temporary was made for the TARGET
! dummies of LK_Work_Block (the pointers would then dangle). The dummies here are assumed-shape
! without CONTIGUOUS and are therefore never copied. One check per block, outside the hot loops.
! A zero-size array (e.g. a symmetry block without basis functions) is not checked: associated()
! is always .false. for a zero-size target, and nothing is accessed through such a pointer.

  type(LK_Work_Type), intent(in) :: W
  real(kind=wp), target, intent(in) :: C(:,:), K(:), DiaH(:,:)
  real(kind=wp), target, intent(in), optional :: C2(:,:)
  logical(kind=iwp) :: OK

  OK = ((size(C,kind=iwp) == 0) .or. associated(W%C,C)) .and. ((size(K,kind=iwp) == 0) .or. associated(W%K,K)) .and. &
       ((size(DiaH,kind=iwp) == 0) .or. associated(W%DiaH,DiaH))
  if (present(C2)) OK = OK .and. ((size(C2,kind=iwp) == 0) .or. associated(W%C2,C2))
  if (.not. OK) call SysAbendMsg('LK_Work_Block','work pointers do not alias the caller''s arrays','(copy-in temporary)')

end subroutine LK_Work_Check

!***********************************************************************
subroutine LK_Exch_Block(W,nK,nThr,DoScreen,KBuf,XLu,XRead,iAdr)
! Exchange of the density and symmetry block set in W (LK_Work_Block), added to W%K:
!  - slots of the half-transformed vectors in W%LabBig: batched path (lSym >= kSym, or two MO
!    sets or square K for any lSym, kSym) one per
!    orbital and set, per shell iaSh an n1 x nO block at (set-1)*nLD+iOffLab(iaSh)
!    (n1 = nBasSh(lSym,iaSh)*JNUM); otherwise one per thread (one set, triangular K only);
!  - screening of all orbitals (if DoScreen), then either the batched MO transformation and
!    exchange (DGEMMs over orbitals, per shell) or the per-orbital path, threaded over
!    orbitals with the exchange accumulated per thread in KBuf and reduced into W%K at the end;
!  - optional (batched path): the set-1 vectors stored on or read from unit XLu (XRead) between
!    the MO transformation and the exchange (LK_XVec_IO, serial; iAdr advanced).
!   W         (inout)  work state: sets the slot pointers W%LabP(iaSh,:)%A into W%LabBig (inout because
!                      nvfortran rejects a pointer assignment through an intent(in) dummy); the arrays
!                      it points to are written as described in the kernels
!   nK        (in)     length of the output block W%K (= size(W%K), checked in LK_Exch_Run)
!   nThr      (in)     number of threads
!   DoScreen  (in)     (re)do the screening of the orbitals (first batch of the reduced set)
!   KBuf      (inout)  KBuf(1:nK,0:nThr-1) per-thread exchange (allocated only if nThr > 1 and
!                      the per-orbital path is used); zero on entry and on exit
!   XLu, XRead, iAdr (in, in, inout)  optional, all three together

  type(LK_Work_Type), intent(inout) :: W
  integer(kind=iwp), intent(in) :: nK, nThr
  logical(kind=iwp), intent(in) :: DoScreen
  real(kind=wp), allocatable, intent(inout) :: KBuf(:,:)
  integer(kind=iwp), intent(in), optional :: XLu
  logical(kind=iwp), intent(in), optional :: XRead
  integer(kind=iwp), intent(inout), optional :: iAdr
  integer(kind=iwp) :: iaSh, iOff, iThr, jK, n1, nO
  logical(kind=iwp) :: Batch

  nO = W%nO
  ! batched (DGEMM over orbitals) MO transformation for lSym >= kSym, and for lSym < kSym with
  ! two MO sets or square K (which only the batched exchange has); else the per-orbital path
  Batch = (W%lSym >= W%kSym) .or. (W%nSet > 1) .or. W%KSq
  if ((W%lSym < W%kSym) .and. present(XLu)) &
    call SysAbendMsg('LK_Exch_Block','the vector cache needs lSym >= kSym','(nSym = 1 only)')

  ! Lab slots: one per orbital (batched; per shell an n1 x nO block) or one per thread
  iOff = 0
  do iaSh=1,nShell
    n1 = nBasSh(W%lSym,iaSh)*W%JNUM
    if (Batch) then
      W%iOffLab(iaSh) = iOff
      do jK=1,nO
        W%LabP(iaSh,jK)%A(1:n1) => W%LabBig(iOff+(jK-1)*n1+1:iOff+jK*n1)
      end do
      iOff = iOff+n1*nO
    else
      do iThr=0,nThr-1
        W%LabP(iaSh,iThr)%A(1:n1) => W%LabBig(iThr*nBas(W%lSym)*W%JNUM+iOff+1:iThr*nBas(W%lSym)*W%JNUM+iOff+n1)
      end do
      iOff = iOff+n1
    end if
  end do

  ! the exchange itself, with W%K and W%LabBig as explicit-shape dummies (see LK_Exch_Run)
  call LK_Exch_Run(W,nK,W%K,size(W%LabBig,kind=iwp),W%LabBig,nThr,Batch,DoScreen,KBuf,XLu,XRead,iAdr)

end subroutine LK_Exch_Block

!***********************************************************************
subroutine LK_Exch_Run(W,nK,K,nLB,LabBig,nThr,Batch,DoScreen,KBuf,XLu,XRead,iAdr)
! The screening, MO transformation and exchange of LK_Exch_Block (see there), after the Lab slots
! are set. K(nK) and LabBig(nLB) are W%K and W%LabBig, passed here as explicit-shape TARGET dummies;
! below, the output K and the batched vectors are accessed only through these dummies (one access
! path: the batched kernels get them as explicit-shape arguments, and every BLAS operand is a
! section of an explicit-shape array, i.e. simply contiguous; the per-orbital path accumulates in
! K or KBuf and reads its vectors only through the slot pointers W%LabP). Classic ifort 13 does
! not see the contiguous pointer components W%K, W%LabBig as contiguous; with sections of them as
! DGEMM operands (W%K(iOffAB+1:), W%LabBig(kk+1:)) the batched exchange was lost (K = 0 in C1,
! test:intel13 of !1004). The entry check aborts if a copy-in temporary was made for K or LabBig.
!   Batch     (in)     the batched path, as in LK_Exch_Block
!   others as in LK_Exch_Block

  type(LK_Work_Type), intent(inout) :: W
  integer(kind=iwp), intent(in) :: nK, nLB, nThr
  real(kind=wp), target, intent(inout) :: K(nK), LabBig(nLB)
  logical(kind=iwp), intent(in) :: Batch, DoScreen
  real(kind=wp), allocatable, intent(inout) :: KBuf(:,:)
  integer(kind=iwp), intent(in), optional :: XLu
  logical(kind=iwp), intent(in), optional :: XRead
  integer(kind=iwp), intent(inout), optional :: iAdr
  integer(kind=iwp) :: i, iaSh, iSet, iSh, iThr, jK, nO

  if (((nK > 0) .and. (.not. associated(W%K,K))) .or. ((nLB > 0) .and. (.not. associated(W%LabBig,LabBig)))) &
    call SysAbendMsg('LK_Exch_Run','K or LabBig does not alias W%K or W%LabBig','(copy-in temporary)')
  nO = W%nO

  ! Thread safe: the orbitals (screening, per-orbital path) and the shells (batched path) are
  ! independent, see the "Writes through W" line of each kernel; in the per-orbital path every
  ! thread accumulates its exchange in its own column KBuf(:,iThr) (or directly in K with one
  ! thread), and the columns are reduced into K after the loop, element by element.
!$omp parallel default(none) shared(Batch,DoScreen,K,KBuf,LabBig,nK,nLB,nO,nShell,nThr,W) &
!$omp private(i,iaSh,iSet,iSh,iThr,jK) if(nThr > 1)
  iThr = 0
# ifdef _OPENMP
  iThr = omp_get_thread_num()
# endif
  if (DoScreen) then
!$omp do schedule(dynamic)
    do jK=1,nO
      call LK_Screen(W,jK,iThr)
    end do
!$omp end do
  end if
  if (Batch) then
    ! shell lists of the orbitals as flags InL, the shell maxima MLs and the vector cuts CutV
!$omp do schedule(static)
    do jK=1,nO
      do iSet=1,W%nSet
        if (W%UseCut) W%CutV(jK,iSet) = LK_ThrV(W%tau,W%nnO,W%NumVT,W%MLk(1,jK+W%kOffK,W%nSet+1-iSet))
        W%InL(:,jK,iSet) = .false.
        W%MLs(:,jK,iSet) = Zero
        do iSh=1,W%Indx(0,jK+W%kOffK,iSet)
          W%InL(W%Indx(iSh,jK+W%kOffK,iSet),jK,iSet) = .true.
          W%MLs(W%Indx(iSh,jK+W%kOffK,iSet),jK,iSet) = W%MLk(iSh,jK+W%kOffK,iSet)
        end do
      end do
    end do
!$omp end do
!$omp do schedule(dynamic)
    do iaSh=1,nShell
      call LK_MOtr_Batch(W,iaSh,iThr,nLB,LabBig)
    end do
!$omp end do
  else
!$omp do schedule(dynamic)
    do jK=1,nO
      call LK_MOtr(W,jK,iThr,iThr)
      if (nThr > 1) then
        call LK_Exch(W,jK,iThr,iThr,KBuf(1:nK,iThr))
      else
        call LK_Exch(W,jK,iThr,iThr,K)
      end if
    end do
!$omp end do
  end if
  if ((nThr > 1) .and. (.not. Batch)) then
!$omp do schedule(static)
    do i=1,nK
      K(i) = K(i)+sum(KBuf(i,:))
      KBuf(i,:) = Zero
    end do
!$omp end do
  end if
!$omp end parallel

  if (.not. Batch) return

  ! the set-1 vectors to or from the cache (serial, in the order of the orbitals)
  if (present(XLu)) call LK_XVec_IO(W,XLu,iAdr,XRead,nLB,LabBig)

  ! Thread safe: each shell iaSh updates its own K blocks (iaSh,ibSh): no reduction
!$omp parallel default(none) shared(K,LabBig,nK,nLB,nShell,nThr,W) private(iaSh,iThr) if(nThr > 1)
  iThr = 0
# ifdef _OPENMP
  iThr = omp_get_thread_num()
# endif
!$omp do schedule(dynamic)
  do iaSh=nShell,1,-1
    call LK_Exch_Batch(W,iaSh,iThr,nK,K,nLB,LabBig)
  end do
!$omp end do
!$omp end parallel

end subroutine LK_Exch_Run

!***********************************************************************
subroutine LK_Act_Tr1(A,nA,L_Full,Laq,JSYM,iLoc,JNUM,iShp_rs,kOffSh,nThr,A2,Laq2,DoA)
! First half active transformation: Laq: L(v,b,J) = sum_a A(v,a) L(a,b,J) for the JNUM vectors
! of symmetry JSYM in L_Full, and optionally the same for a second set A2 (same nA) into Laq2, in
! the SAME DGEMMs (the columns of A and A2 side by side: one DGEMM per shell pair).
! Same result as CHO_X_getVtra (iSwap=0), but read from L_Full (built by LK_GetShFull) with one
! DGEMM per shell pair, instead of a second scatter of the reduced-set vectors. L_Full holds only
! blocks with Sym(first index) >= Sym(second index), so b is the first index if Sym(b) >= Sym(a),
! else a. Threaded over the shells of b (distinct output columns).
!   A        (in)     active orbitals, A%SB(iS)%A2(nA(iS),nBas(iS)) (orbital first)
!   nA       (in)     number of active orbitals per irrep
!   L_Full   (in)     the vectors of the batch (Cho_LK_Map)
!   Laq      (inout)  L(v,b,J), SBA storage iSwap = 0 (Laq%SB(sym(v))%A3(v,b,J)), overwritten (if DoA)
!   JSYM, iLoc, JNUM, iShp_rs, kOffSh (in)  as in Cho_LK_Map / the LK drivers; nThr (in) threads
!   A2, Laq2 (in, inout)  optional second set and its result (both or neither)
!   DoA      (in)     optional (default .true.): .false. skips set A (e.g. read from a cache)

  type(DSBA_Type), intent(in) :: A
  integer(kind=iwp), intent(in) :: nA(8), JSYM, iLoc, JNUM, iShp_rs(:), kOffSh(:,:), nThr
  type(L_Full_Type), intent(in) :: L_Full
  type(SBA_Type), intent(inout) :: Laq
  type(DSBA_Type), intent(in), optional :: A2
  type(SBA_Type), intent(inout), optional :: Laq2
  logical(kind=iwp), intent(in), optional :: DoA
  integer(kind=iwp) :: c0, i1, ib, iShp, iSymA, iSymB, iThr, jv, kaSh, kbSh, kOa, kOb, mT, MxB, naSh, nb, nT, nv, t
  logical(kind=iwp) :: Do1, Do2
  real(kind=wp), allocatable :: CT(:,:)
  real(kind=wp), allocatable, target :: Wt(:,:)
  real(kind=wp), contiguous, pointer :: W(:,:,:)

  Do1 = .true.
  if (present(DoA)) Do1 = DoA
  Do2 = present(A2) .and. present(Laq2)
  nT = 0
  if (Do1) nT = nT+1
  if (Do2) nT = nT+1
  if (nT == 0) return

  do iSymB=1,nSym ! symmetry of b (AO index kept)
    iSymA = Mul(iSymB,JSYM) ! symmetry of a (AO index contracted) and of v
    nv = nA(iSymA)
    if (nv*nBas(iSymA)*nBas(iSymB) == 0) cycle
    mT = nT*nv
    call mma_allocate(CT,nBas(iSymA),mT,Label='CT')
    c0 = 0
    if (Do1) then
      CT(:,1:nv) = transpose(A%SB(iSymA)%A2(1:nv,1:nBas(iSymA)))
      c0 = nv
    end if
    if (Do2) CT(:,c0+1:c0+nv) = transpose(A2%SB(iSymA)%A2(1:nv,1:nBas(iSymA)))
    ! per-thread scratch W of one shell kbSh: column iThr of Wt, allocated here (outside the
    ! parallel region: mma_allocate is not thread safe)
    MxB = maxval(nBasSh(iSymB,1:nShell))
    call mma_allocate(Wt,MxB*JNUM*mT,nThr,Label='Wt')

    ! Thread safe: shell kbSh writes only the columns kOffSh(kbSh)+1..+nb of Laq (Laq2) and the
    ! thread's own column of Wt; everything else is read only.
!$omp parallel do default(none) &
!$omp shared(CT,Do1,Do2,iLoc,iShp_rs,iSymA,iSymB,JNUM,JSym,kOffSh,L_Full,Laq,Laq2,mT,nBas,nBasSh,nnBstRSh,nShell,nv,Wt) &
!$omp private(c0,i1,ib,iShp,iThr,jv,kaSh,kbSh,kOa,kOb,naSh,nb,t,W) schedule(dynamic) if(nThr > 1)
    do kbSh=1,nShell
      nb = nBasSh(iSymB,kbSh)
      if (nb == 0) cycle
      kOb = kOffSh(kbSh,iSymB)
#     ifdef _OPENMP
      iThr = omp_get_thread_num()+1
#     else
      iThr = 1
#     endif
      if (iSymB >= iSymA) then
        W(1:nb,1:JNUM,1:mT) => Wt(1:nb*JNUM*mT,iThr)
      else
        W(1:mT,1:JNUM,1:nb) => Wt(1:nb*JNUM*mT,iThr)
      end if
      W(:,:,:) = Zero
      do kaSh=1,nShell
        naSh = nBasSh(iSymA,kaSh)
        iShp = iTri(kaSh,kbSh)
        if (iShp_rs(iShp) <= 0) cycle
        if (naSh*nnBstRSh(JSym,iShp_rs(iShp),iLoc) <= 0) cycle
        kOa = kOffSh(kaSh,iSymA)
        if (iSymB >= iSymA) then
          ! W(bJ,v) += sum_a L(bJ,a) * CT(a,v)
          i1 = 1
          if (kbSh < kaSh) i1 = 2
          call DGEMM_('N','N',nb*JNUM,mT,naSh,One,L_Full%SPB(iSymB,iShp_rs(iShp),i1)%A21,nb*JNUM,CT(kOa+1,1),nBas(iSymA),One,W, &
                      nb*JNUM)
        else
          ! W(v,Jb) += sum_a CT(a,v) * L(a,Jb)
          i1 = 1
          if (kaSh < kbSh) i1 = 2
          call DGEMM_('T','N',mT,JNUM*nb,naSh,One,CT(kOa+1,1),nBas(iSymA),L_Full%SPB(iSymA,iShp_rs(iShp),i1)%A12,naSh,One,W,mT)
        end if
      end do
      c0 = 0
      do t=1,2
        if ((t == 1) .and. (.not. Do1)) cycle
        if ((t == 2) .and. (.not. Do2)) cycle
        do jv=1,JNUM
          do ib=1,nb
            if (iSymB >= iSymA) then
              if (t == 1) then
                Laq%SB(iSymA)%A3(1:nv,kOb+ib,jv) = W(ib,jv,c0+1:c0+nv)
              else
                Laq2%SB(iSymA)%A3(1:nv,kOb+ib,jv) = W(ib,jv,c0+1:c0+nv)
              end if
            else
              if (t == 1) then
                Laq%SB(iSymA)%A3(1:nv,kOb+ib,jv) = W(c0+1:c0+nv,jv,ib)
              else
                Laq2%SB(iSymA)%A3(1:nv,kOb+ib,jv) = W(c0+1:c0+nv,jv,ib)
              end if
            end if
          end do
        end do
        c0 = c0+nv
      end do
    end do
!$omp end parallel do

    call mma_deallocate(Wt)
    call mma_deallocate(CT)
  end do

end subroutine LK_Act_Tr1

!***********************************************************************
subroutine LK_Act_Vecs(A,nA,L_Full,Laq,Lxy,JSYM,iLoc,JNUM,iShp_rs,kOffSh,nThr,Lat)
! The ONE source of the half and fully transformed vectors of an orbital set A for the extras
! Ext_IntPWXY and Ext_IntJK2 (step 3c-2 changes only where Laq comes from: cache or computed):
!   Laq: L(v,b,J) = sum_a A(v,a) L(a,b,J)            (LK_Act_Tr1, from L_Full)
!   Lxy: L(vw,J)  = sum_b L(v,b,J) A(w,b)            (sym(v) = sym(w): column-wise upper triangle
!                                                     (v,w), v <= w, at nTri(w-1)+v; JSYM /= 1:
!                                                     the blocks sym(v) < sym(w))
!   Lat: L(b,v,J) = Laq(v,b,J)  (optional; the order of Ext_IntJK2's exchange DGEMMs)
!   A        (in)     orbitals, A%SB(iS)%A2(nA(iS),nBas(iS)) (orbital first); nA (in)
!   L_Full   (in)     the vectors of the batch (Cho_LK_Map)
!   Laq      (inout)  SBA iSwap = 0 (Laq%SB(sym(v))%A3(v,b,J)), overwritten
!   Lxy      (inout)  SBA iSwap = 5, overwritten
!   JSYM, iLoc, JNUM, iShp_rs, kOffSh, nThr (in)  as for LK_Act_Tr1
!   Lat      (inout)  optional, SBA iSwap = 1 (Lat%SB(sym(b))%A3(b,v,J)), overwritten

  type(DSBA_Type), intent(in) :: A
  integer(kind=iwp), intent(in) :: nA(8), JSYM, iLoc, JNUM, iShp_rs(:), kOffSh(:,:), nThr
  type(L_Full_Type), intent(in) :: L_Full
  type(SBA_Type), intent(inout) :: Laq, Lxy
  type(SBA_Type), intent(inout), optional :: Lat
  integer(kind=iwp) :: iSymb, iSymv, iv, JVC, NAv, NAw

  call LK_Act_Tr1(A,nA,L_Full,Laq,JSYM,iLoc,JNUM,iShp_rs,kOffSh,nThr)
  do iSymb=1,nSym
    iSymv = Mul(JSYM,iSymb)
    NAv = nA(iSymv)
    NAw = nA(iSymb)
    if (NAv*NAw == 0) cycle
    if (JSYM == 1) then
      do JVC=1,JNUM
        call DGEMM_Tri('N','T',NAv,NAv,NBAS(iSymb),One,Laq%SB(iSymb)%A3(:,:,JVC),NAv,A%SB(iSymb)%A2,NAv,Zero, &
                       Lxy%SB(iSymb)%A2(:,JVC),NAv)
      end do
    else if (iSymv < iSymb) then
      do JVC=1,JNUM
        call DGEMM_('N','T',NAv,NAw,NBAS(iSymb),One,Laq%SB(iSymv)%A3(:,:,JVC),NAv,A%SB(iSymb)%A2,NAw,Zero,Lxy%SB(iSymv)%A2(:,JVC), &
                    NAv)
      end do
    end if
  end do
  if (present(Lat)) then
    do iSymb=1,nSym
      iSymv = Mul(JSYM,iSymb)
      if (nA(iSymv)*nBas(iSymb) == 0) cycle
      do JVC=1,JNUM
        do iv=1,nA(iSymv)
          Lat%SB(iSymb)%A3(:,iv,JVC) = Laq%SB(iSymv)%A3(iv,:,JVC)
        end do
      end do
    end do
  end if

end subroutine LK_Act_Vecs

! Define v1_mma_allo_2D, v1_mma_allo_2D_lim, v1_mma_free_2D
! (using _NO_GARBLE_ because the only member is initialized)
#define _TYPE_ type(V1)
#  define _NO_GARBLE_
#  define _SUBR_NAME_ v1_mma
#  define _DIMENSIONS_ 2
#  define _DEF_LABEL_ 'v1_mma'
#  include "mma_allo_template.fh"
#  undef _SUBR_NAME_
#  undef _DIMENSIONS_
#  undef _DEF_LABEL_
#  undef _NO_GARBLE_
#undef _TYPE_

end module Cho_LK_Kernels
