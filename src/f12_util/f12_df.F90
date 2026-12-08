!***********************************************************************
! This file is part of OpenMolcas.                                     *
!                                                                      *
! OpenMolcas is free software; you can redistribute it and/or modify   *
! it under the terms of the GNU Lesser General Public License, v. 2.1. *
! OpenMolcas is distributed in the hope that it will be useful, but it *
! is provided "as is" and without any express or implied warranties.   *
! For more details see the full text of the license in the file        *
! LICENSE or in <http://www.gnu.org/licenses/>.                        *
!***********************************************************************
!
! Density fitting (RI) for the F12 integrals with the RI auxiliary basis
! of GATEWAY (acCD by default; aCD from OBS+ABS with ABSCholesky; RIJ...),
! using Molcas' RI integral structure: three-center integrals as quartets
! (dummy,P|a,b) and two-center integrals as (dummy,P|dummy,Q), for any F12
! kernel (F12_Hooks) or Coulomb, over the union basis OBS+ABS.
!
! Robust fitting (Manby 2003; Werner, Adler, Manby 2007, eq. 84) with the
! Coulomb metric V = (P|Q), in the symmetric form with A = V^-1/2:
!   (ip|K|jq) = Cg^T CK + CK^T Cg - Cg^T (A K2 A) Cg,
!   Cg = A (P|ip), CK = A (P|K|ip), K2 = (P|K|Q);  Coulomb: Cg^T Cg.
!
! Algorithm: the three-center integrals are evaluated in batches of
! auxiliary shells (memory nPbatch*nUT^2) and half-transformed at once,
! H(P,i,b) = sum_a (P|K|ab) C(a,i); only A H (nAux*nO*nUT) is kept per
! kernel. Without symmetry, union shell pairs with negligible overlap are
! skipped. J needs the full (P|cd): a second Coulomb pass contracts it
! with the fitted density coefficients.

module F12_DF

use F12_Union, only: iUnion, nUT, nXT
use Index_Functions, only: nTri_Elem
use F12_CABS, only: F12_DGEMM, F12_Syev
use F12_Hooks_Mod, only: F12_Hooks
use Para_Info, only: Is_Real_Par, MyRank, nProcs
use Gateway_Info, only: CutInt, ThrInt
use Int_Options, only: Disc, Disc_Mx, DoFock, DoIntegrals, ExFac, FckNoClmb, FckNoExch, Init_Int_Options, PreSch, Thize
use Integral_interfaces, only: Int_PostProcess, int_wrout
use k2_arrays, only: DeDe
use BLAS_wrappers, only: dgemm_, dgemv_
use stdalloc, only: mma_allocate, mma_deallocate, mma_maxDBLE
use Constants, only: Zero, One, Two, Half
use Definitions, only: wp, iwp, u6

implicit none
private

! nB3Kept: rows of B3b kept after the Coulomb pass (see B3Kept); nPairSkip,
! nPairTot: pair screening statistics (pairs skipped by ThrPair, all pairs)
integer(kind=iwp) :: nB3Kept = 0, nPairSkip = 0, nPairTot = 0
! wall-clock timers: 1 integrals, 2 metric, 3 half transformation, 4 J/K, 5 blocks
real(kind=wp) :: TimDF(5) = Zero
! B3Kept: the Coulomb three-center integrals of all auxiliary functions
! (single batch, all union pairs) are kept in B3b after the Coulomb pass, so
! that J needs no second integral pass.
! K2Open: the integral environment of Setup_Ints (shell-pair k2 data of the
! union+RI basis, mode 'ALL') is kept between the integral passes; built
! once with the Coulomb kernel (the F12 hooks are set afterwards; with
! CutInt = 1e-30 the k2 estimates do not screen anything). Freed by
! F12_DF_CloseK2 (F12_DF_Free, and before any other Setup_Ints caller).
! KerIsCoul: the current kernel is the Coulomb operator (AHK = AHg).
! TwoCenter: the current pass computes two-center integrals (P|K|Q) only (Act_DF).
! OwnDeDe: F12_Int_Open made the dummy DeDe allocation (freed by F12_Int_Close).
logical(kind=iwp) :: B3Kept = .false., K2Open = .false., KerIsCoul = .true., OwnDeDe = .false., TwoCenter = .false.
! PosB(P): row of the auxiliary function P in the batch buffer B3b
integer(kind=iwp), allocatable :: PosB(:)
! metric V^-1/2; A H for Coulomb (kept until F12_DF_Free) and the current
! kernel; Kt = A K2 A; raw two-center integrals of the last pass; B3b: batch
! buffer for the three-center integrals
real(kind=wp), allocatable :: AHalf(:,:), AHg(:,:,:), AHK(:,:,:), B3b(:,:,:), Kt(:,:), M2(:,:)
! relative cutoff of the metric eigenvalues; pair screening threshold (overlap estimate)
real(kind=wp), parameter :: ThrMetric = 1.0e-10_wp, ThrPair = 1.0e-14_wp

! Act_DF and F12_Store_DF are public only because they are passed as actual
! arguments (older gfortran flags them as unused otherwise)
public :: Act_DF, F12_Bcast, F12_DF_Block, F12_DF_Block_Sym, F12_DF_CloseK2, F12_DF_Free, F12_DF_JK, F12_DF_Metric, &
          F12_DF_Prepare, F12_DF_Restrict, F12_GSum, F12_Int_Close, F12_Int_Open, F12_Par, F12_Slice, F12_Store_DF

contains

! Coulomb metric V = (P|Q) -> A = V^-1/2 (pseudo-inverse, result in AHalf):
! eigenvalues below ThrV times the largest are dropped, nDrop of them
subroutine F12_DF_Metric(V,ThrV,nDrop)

  real(kind=wp), intent(in) :: V(nXT,nXT), ThrV
  integer(kind=iwp), intent(out) :: nDrop
  integer(kind=iwp) :: k
  real(kind=wp), allocatable :: U(:,:), Us(:,:), W(:)

  if (allocated(AHalf)) call mma_deallocate(AHalf)
  call mma_allocate(AHalf,nXT,nXT,label='AHalf')
  call mma_allocate(U,nXT,nXT,label='U')
  call mma_allocate(Us,nXT,nXT,label='Us')
  call mma_allocate(W,nXT,label='W')
  U(:,:) = V(:,:)
  call F12_Syev(U,W)
  nDrop = 0
  do k=1,nXT
    if (W(k) > ThrV*W(nXT)) then
      Us(:,k) = U(:,k)/sqrt(W(k))
    else
      Us(:,k) = Zero
      nDrop = nDrop+1
    end if
  end do
  call F12_DGEMM('N','T',Us,U,AHalf)
  call mma_deallocate(U)
  call mma_deallocate(Us)
  call mma_deallocate(W)

end subroutine F12_DF_Metric

! Y = Cg1^T CK2 + CK1^T Cg2 - Cg1^T (Kx Cg2)
subroutine Robust(Cg1,CK1,Cg2,CK2,Kx,Y)
  real(kind=wp), contiguous, intent(in) :: Cg1(:,:), CK1(:,:), Cg2(:,:), CK2(:,:), Kx(:,:)
  real(kind=wp), contiguous, intent(out) :: Y(:,:)
  real(kind=wp), allocatable :: Tm(:,:)
  call F12_DGEMM('T','N',Cg1,CK2,Y)
  call F12_DGEMM('T','N',CK1,Cg2,Y,.true.)
  call mma_allocate(Tm,size(Cg2,1,kind=iwp),size(Cg2,2,kind=iwp),label='Tm')
  call F12_DGEMM('N','N',Kx,Cg2,Tm)
  Tm(:,:) = -Tm(:,:)
  call F12_DGEMM('T','N',Cg1,Tm,Y,.true.)
  call mma_deallocate(Tm)
end subroutine Robust

! density-fitted J and K over the union basis (needs the metric):
!   FJ(c,d) = 1/2 sum_tu D_tu (tu|cd),  FK(b,d) = 1/2 sum_tu D_tu (bt|ud)
! AHgIn: A (P|ib) if available (else computed here); JDone: FJ was already
! formed in the integral pass (F12_DF_Prepare), only FK is computed
subroutine F12_DF_JK(CO,nO,D,FJ,FK,AHgIn,JDone)

  integer(kind=iwp), intent(in) :: nO
  real(kind=wp), intent(in) :: CO(nUT,nO), D(nO,nO)
  real(kind=wp), intent(inout) :: FJ(nUT,nUT)
  real(kind=wp), intent(out) :: FK(nUT,nUT)
  real(kind=wp), intent(in), optional, target :: AHgIn(nXT,nO,nUT)
  logical(kind=iwp), intent(in), optional :: JDone
  integer(kind=iwp) :: ib
  logical(kind=iwp) :: DoJ
  real(kind=wp), allocatable :: Fv(:), Hx(:,:,:), w(:), W2(:,:), wK(:), Z(:,:,:)
  real(kind=wp), allocatable, target :: AHl(:,:,:)
  real(kind=wp), pointer, contiguous :: AH(:,:,:)

  DoJ = .true.
  if (present(JDone)) DoJ = .not. JDone

  if (present(AHgIn)) then
    AH => AHgIn
  else
    call mma_allocate(Hx,nXT,nO,nUT,label='Hx')
    call Eval_DF(.false.,.false.,CO,nO,Hx)
    call mma_allocate(AHl,nXT,nO,nUT,label='AHl')
    call mma_allocate(W2,nXT,nO*nUT,label='W2')
    call F12_DGEMM('N','N',AHalf,reshape(Hx,[nXT,nO*nUT]),W2)
    AHl(:,:,:) = reshape(W2,[nXT,nO,nUT])
    call mma_deallocate(W2)
    call mma_deallocate(Hx)
    AH => AHl
  end if
  ! J: FJ(c,d) = sum_P (P|cd) w(P) with the fitted density w, from the kept
  ! Coulomb integrals or a second Coulomb pass
  call mma_allocate(w,nXT,label='w')
  if (DoJ) call Fit_Density(AH,CO,nO,D,w)
  if (.not. DoJ) then
    call Drop_B3()
  else if (B3Kept) then
    call mma_allocate(wK,nB3Kept,label='wK')
    wK(:) = Zero
    do ib=1,nXT
      if (PosB(ib) > 0) wK(PosB(ib)) = w(ib)
    end do
    call mma_allocate(Fv,nUT*nUT,label='Fv')
    call dgemv_('T',nB3Kept,nUT*nUT,One,B3b,nB3Kept,wK,1,Zero,Fv,1)
    FJ(:,:) = reshape(Fv,[nUT,nUT])
    call mma_deallocate(Fv)
    call mma_deallocate(wK)
    call Drop_B3()
  else
    call Eval_DF(.false.,.false.,CO,nO,wJ=w,FJ=FJ)
  end if
  ! K: Z(P,t,d) = sum_u AH(P,u,d) D(u,t); FK = 1/2 AH^T Z over (P,t)
  call mma_allocate(Z,nXT,nO,nUT,label='Z')
  do ib=1,nUT
    call F12_DGEMM('N','N',AH(:,:,ib),D,Z(:,:,ib))
  end do
  call F12_DGEMM('T','N',reshape(AH,[nXT*nO,nUT]),reshape(Z,[nXT*nO,nUT]),FK)
  FK(:,:) = Half*FK(:,:)
  call mma_deallocate(Z)
  call mma_deallocate(w)
  if (allocated(AHl)) call mma_deallocate(AHl)
  nullify(AH)

end subroutine F12_DF_JK

! fitted density w = A g, g(Q) = 1/2 sum_tu D_tu (A(Q|tu)), from AH = A (P|ib)
! (only the OBS columns b of AH contribute: CO has no ABS components)
subroutine Fit_Density(AH,CO,nO,D,w)

  integer(kind=iwp), intent(in) :: nO
  real(kind=wp), intent(in) :: AH(nXT,nO,nUT), CO(nUT,nO), D(nO,nO)
  real(kind=wp), intent(out) :: w(nXT)
  integer(kind=iwp) :: t, u
  real(kind=wp), allocatable :: g(:), Ht(:,:), W2(:,:)

  call mma_allocate(Ht,nXT*nO,nO,label='Ht')
  call F12_DGEMM('N','N',reshape(AH,[nXT*nO,nUT]),CO,Ht)
  call mma_allocate(g,nXT,label='g')
  g(:) = Zero
  do t=1,nO
    do u=1,nO
      if (D(t,u) /= Zero) g(:) = g(:)+Half*D(t,u)*Ht((t-1)*nXT+1:t*nXT,u)
    end do
  end do
  call mma_deallocate(Ht)
  call mma_allocate(W2,nXT,1,label='W2')
  call F12_DGEMM('N','N',AHalf,reshape(g,[nXT,1]),W2)
  w(:) = W2(:,1)
  call mma_deallocate(W2)
  call mma_deallocate(g)

end subroutine Fit_Density

! DF counterpart of F12_Make_I2 (see F12_Transform): integrals of the kernel
! (Coulomb if .not. UseF12), half-transformed with CO and multiplied by the
! metric; for Coulomb also the metric and, if requested, J and K over the
! union: FJ = 1/2 sum_tu D_tu (tu|cd), FK = 1/2 sum_tu D_tu (ct|ud)
recursive subroutine F12_DF_Prepare(UseF12,CO,nO,FJ,FK,DOcc,OBSOnly)

  logical(kind=iwp), intent(in) :: UseF12
  integer(kind=iwp), intent(in) :: nO
  real(kind=wp), intent(in) :: CO(nUT,nO)
  real(kind=wp), intent(out), optional :: FJ(nUT,nUT), FK(nUT,nUT)
  real(kind=wp), intent(in), optional :: DOcc(nO,nO)
  logical(kind=iwp), intent(in), optional :: OBSOnly
  integer(kind=iwp) :: MaxMem, nDrop
  logical(kind=iwp) :: TwoStep
  real(kind=wp), allocatable :: D(:,:), H(:,:,:), Tm(:,:), w(:)

  if (allocated(AHK)) call mma_deallocate(AHK)
  if (allocated(Kt)) call mma_deallocate(Kt)
  if (UseF12) then
    if (.not. allocated(AHg)) then
      call F12_DF_Prepare(.false.,CO,nO)
    else if (size(AHg,2,kind=iwp) /= nO) then
      call F12_DF_Prepare(.false.,CO,nO)
    end if
  end if
  call Tim(0)
  call mma_allocate(H,nXT,nO,nUT,label='H')
  ! Coulomb with J and K: if the three-center integrals cannot be kept for J
  ! (MPI, or more than 1/3 of the memory; see Eval_DF), J is formed in the
  ! same pass as H with the fitted density from a cheap OBS-only pre-pass
  ! (the occupied orbitals have no ABS components), instead of a second
  ! full Coulomb pass
  TwoStep = (.not. UseF12) .and. present(FJ) .and. present(FK)
  if (TwoStep .and. present(OBSOnly)) TwoStep = .not. OBSOnly
  if (TwoStep) then
    call mma_maxDBLE(MaxMem)
    TwoStep = F12_Par() .or. ((MaxMem/3)/max(1,nUT*nUT) < nXT)
  end if
  if (TwoStep) then
    call Eval_DF(.false.,.true.,CO,nO,H,OBSOnly=.true.)
    call Tim(1)
    call F12_DF_Metric(M2,ThrMetric,nDrop)
    if (nDrop > 0) write(u6,'(6x,a,i6)') 'F12_DF: metric eigenvalues dropped:',nDrop
    call Tim(2)
    if (allocated(AHg)) call mma_deallocate(AHg)
    call mma_allocate(AHg,nXT,nO,nUT,label='AHg')
    call AMul(H,AHg)
    call Occ_Density()
    call mma_allocate(w,nXT,label='w')
    call Fit_Density(AHg,CO,nO,D,w)
    call Tim(4)
    call Eval_DF(.false.,.false.,CO,nO,H,wJ=w,FJ=FJ)
    call mma_deallocate(w)
    call Tim(1)
    call AMul(H,AHg)
    call Tim(3)
    call F12_DF_JK(CO,nO,D,FJ,FK,AHg,JDone=.true.)
    call mma_deallocate(D)
    call Tim(4)
    KerIsCoul = .true.
    call mma_deallocate(H)
    return
  end if
  call Eval_DF(UseF12,.true.,CO,nO,H,OBSOnly=OBSOnly,KeepB3=(.not. UseF12) .and. present(FJ))
  call Tim(1)
  if (.not. UseF12) then
    ! relative eigenvalue cutoff of the metric: 1e-10 makes the fitted
    ! integrals reproducible across BLAS libraries/threads (1e-14: 1e-7 Eh
    ! scatter in E(F12) for acCD, H2O cc-pVTZ-F12), at no loss of accuracy
    call F12_DF_Metric(M2,ThrMetric,nDrop)
    if (nDrop > 0) write(u6,'(6x,a,i6)') 'F12_DF: metric eigenvalues dropped:',nDrop
    call Tim(2)
    if (allocated(AHg)) call mma_deallocate(AHg)
    call mma_allocate(AHg,nXT,nO,nUT,label='AHg')
    call AMul(H,AHg)
    call Tim(3)
    if (present(FJ) .and. present(FK)) then
      call Occ_Density()
      call F12_DF_JK(CO,nO,D,FJ,FK,AHg)
      call mma_deallocate(D)
      call Tim(4)
    end if
    KerIsCoul = .true.
  else
    call mma_allocate(AHK,nXT,nO,nUT,label='AHK')
    call AMul(H,AHK)
    call mma_allocate(Kt,nXT,nXT,label='Kt')
    call mma_allocate(Tm,nXT,nXT,label='Tm')
    call F12_DGEMM('N','N',AHalf,M2,Tm)
    call F12_DGEMM('N','N',Tm,AHalf,Kt)
    call mma_deallocate(Tm)
    KerIsCoul = .false.
    call Tim(3)
  end if
  call mma_deallocate(H)

  contains

  ! Out = A Hin, A = V^-1/2 (AHalf): fitted half-transformed integrals
  subroutine AMul(Hin,Out)
    real(kind=wp), intent(in) :: Hin(nXT,nO*nUT)
    real(kind=wp), intent(out) :: Out(nXT,nO*nUT)
    call F12_DGEMM('N','N',AHalf,Hin,Out)
  end subroutine AMul

  ! occupied density D (DOcc, or doubly occupied orbitals)
  subroutine Occ_Density()
    integer(kind=iwp) :: k
    call mma_allocate(D,nO,nO,label='D')
    if (present(DOcc)) then
      D(:,:) = DOcc(:,:)
    else
      D(:,:) = Zero
      do k=1,nO
        D(k,k) = Two
      end do
    end if
  end subroutine Occ_Density

end subroutine F12_DF_Prepare

! Bp(P,i,p) = sum_b H(P,i,b) Cp(b,p)
subroutine Pair(H,nO,Cp,np,Bp)
  integer(kind=iwp), intent(in) :: nO, np
  real(kind=wp), intent(in) :: H(nXT*nO,nUT), Cp(nUT,np)
  real(kind=wp), intent(out) :: Bp(nXT*nO,np)
  call F12_DGEMM('N','N',H,Cp,Bp)
end subroutine Pair

! DF counterpart of F12_Block: B(i,p,j,q) = (i p|K|j q), p in C1, q in C2
! Parallel: the sums over the auxiliary index P are split into contiguous
! shares per process (Gram products, Kt Cg), then B is summed.
subroutine F12_DF_Block(C1,n1,C2,n2,B)

  integer(kind=iwp), intent(in) :: n1, n2
  real(kind=wp), intent(in) :: C1(nUT,n1), C2(nUT,n2)
  ! B(nO,n1,nO,n2), nO = size(AHg,2) (occupied transformation orbitals)
  real(kind=wp), intent(out), target :: B(size(AHg,2)*n1*size(AHg,2)*n2)
  integer(kind=iwp) :: m1, m2, nO, nPs, pHi, pLo
  logical(kind=iwp) :: Same
  real(kind=wp), allocatable :: Cg1(:,:), Cg2(:,:), CK1(:,:), CK2(:,:), Kts(:,:), S1(:,:), S2(:,:)
  real(kind=wp), pointer, contiguous :: Y(:,:)

  call Tim(0)
  nO = size(AHg,2,kind=iwp)
  m1 = nO*n1
  m2 = nO*n2
  Y(1:m1,1:m2) => B(1:m1*m2)
  Same = (n1 == n2)
  if (Same) Same = all(C1(:,:) == C2(:,:))
  if (.not. F12_Par()) then
    call mma_allocate(Cg1,nXT,m1,label='Cg1')
    call mma_allocate(Cg2,nXT,m2,label='Cg2')
    call Pair(AHg,nO,C1,n1,Cg1)
    if (.not. Same) call Pair(AHg,nO,C2,n2,Cg2)
    if (Same .and. KerIsCoul) then
      call F12_DGEMM('T','N',Cg1,Cg1,Y)
    else if (Same) then
      ! Y = W + W^T,  W = Cg^T (CK - 1/2 Kt Cg)
      call mma_allocate(CK1,nXT,m1,label='CK1')
      call Pair(AHK,nO,C1,n1,CK1)
      call F12_DGEMM('N','N',Kt,Cg1,Cg2)
      CK1(:,:) = CK1(:,:)-Half*Cg2(:,:)
      call F12_DGEMM('T','N',Cg1,CK1,Y)
      call Sym_Add(Y,m1)
      call mma_deallocate(CK1)
    else if (KerIsCoul) then
      call F12_DGEMM('T','N',Cg1,Cg2,Y)
    else
      call mma_allocate(CK1,nXT,m1,label='CK1')
      call mma_allocate(CK2,nXT,m2,label='CK2')
      call Pair(AHK,nO,C1,n1,CK1)
      call Pair(AHK,nO,C2,n2,CK2)
      call Robust(Cg1,CK1,Cg2,CK2,Kt,Y)
      call mma_deallocate(CK1)
      call mma_deallocate(CK2)
    end if
    call mma_deallocate(Cg1)
    call mma_deallocate(Cg2)
  else
    call F12_Slice(nXT,pLo,pHi)
    nPs = max(0,pHi-pLo+1)
    call mma_allocate(Cg1,nXT,m1,label='Cg1')
    call mma_allocate(Cg2,nXT,m2,label='Cg2')
    call Pair(AHg,nO,C1,n1,Cg1)
    if (.not. Same) call Pair(AHg,nO,C2,n2,Cg2)
    if (nPs == 0) then
      Y(:,:) = Zero
    else if (Same .and. KerIsCoul) then
      call Rows(Cg1,S1)
      call F12_DGEMM('T','N',S1,S1,Y)
    else if (Same) then
      ! Y = W + W^T,  W = Cg^T (CK - 1/2 Kt Cg)
      call mma_allocate(CK1,nXT,m1,label='CK1')
      call Pair(AHK,nO,C1,n1,CK1)
      call Rows(Cg1,S1)
      call Rows(CK1,S2)
      call mma_deallocate(CK1)
      call Rows(Kt,Kts)
      call F12_DGEMM('N','N',Kts,Cg1,Cg2(1:nPs,:))
      S2(:,:) = S2(:,:)-Half*Cg2(1:nPs,:)
      call F12_DGEMM('T','N',S1,S2,Y)
      call Sym_Add(Y,m1)
    else if (KerIsCoul) then
      call Rows(Cg1,S1)
      call Rows(Cg2,S2)
      call F12_DGEMM('T','N',S1,S2,Y)
    else
      ! Y = Cg1^T CK2 + CK1^T Cg2 - Cg1^T (Kt Cg2), P summed over the share
      call mma_allocate(CK1,nXT,m1,label='CK1')
      call mma_allocate(CK2,nXT,m2,label='CK2')
      call Pair(AHK,nO,C1,n1,CK1)
      call Pair(AHK,nO,C2,n2,CK2)
      call Rows(Cg1,S1)
      call Rows(CK2,S2)
      call F12_DGEMM('T','N',S1,S2,Y)
      call mma_deallocate(S2)
      call Rows(Kt,Kts)
      call mma_allocate(S2,nPs,m2,label='S2')
      call F12_DGEMM('N','N',Kts,Cg2,S2)
      S2(:,:) = -S2(:,:)
      call F12_DGEMM('T','N',S1,S2,Y,.true.)
      call mma_deallocate(S1)
      call mma_deallocate(S2)
      call Rows(CK1,S1)
      call Rows(Cg2,S2)
      call F12_DGEMM('T','N',S1,S2,Y,.true.)
      call mma_deallocate(CK1)
      call mma_deallocate(CK2)
    end if
    if (allocated(S1)) call mma_deallocate(S1)
    if (allocated(S2)) call mma_deallocate(S2)
    if (allocated(Kts)) call mma_deallocate(Kts)
    call mma_deallocate(Cg1)
    call mma_deallocate(Cg2)
    call F12_GSum(B,m1*m2)
  end if
  nullify(Y)
  call Tim(5)

  contains

  ! the rows pLo..pHi of A (serial: a copy of A)
  subroutine Rows(A,S)
    real(kind=wp), intent(in) :: A(:,:)
    real(kind=wp), allocatable, intent(out) :: S(:,:)
    call mma_allocate(S,nPs,size(A,2,kind=iwp),label='Rows')
    S(:,:) = A(pLo:pHi,:)
  end subroutine Rows

end subroutine F12_DF_Block

! pair-symmetric DF block (C1 = C2 = C) straight into the packed storage
! (F12_RPack): B(i,P,j,Q) = (i P|K|j Q), i, j the transformation orbitals
! (nO), stored at the internal positions idx(i) of Rp (nI layout, zero
! elsewhere), only P >= Q. Y = A^T B + B^T A over the aux index with A = Cg,
! B = CK - 1/2 Kt Cg (robust fit; Coulomb kernel: Y = Cg^T Cg), formed for
! groups of panels Q0..Q1 (rows P >= Q0); parallel: share of the aux rows,
! Rp summed afterwards
subroutine F12_DF_Block_Sym(C,n,Rp,idx)

  use F12_RPack, only: RP_Nr, RP_Off, RPk_Type

  integer(kind=iwp), intent(in) :: n, idx(size(AHg,2))
  real(kind=wp), intent(in) :: C(nUT,n)
  type(RPk_Type), intent(inout) :: Rp
  integer(kind=iwp) :: c0, gi, gq, h, k0, m, MaxMem, nCol, nI, nO, nPs, nr, nRow, P, pHi, pLo, Q, Q0, Q1, r0
  real(kind=wp), allocatable :: Bm(:,:), Cg(:,:), Kts(:,:), Yb(:,:)

  call Tim(0)
  nO = size(AHg,2,kind=iwp)
  nI = Rp%nI
  m = nO*n
  call F12_Slice(nXT,pLo,pHi)
  nPs = max(0,pHi-pLo+1)
  call mma_allocate(Cg,nXT,m,label='Cg')
  call Pair(AHg,nO,C,n,Cg)
  if (.not. KerIsCoul) then
    call mma_allocate(Bm,nXT,m,label='CKs')
    call Pair(AHK,nO,C,n,Bm)
    call mma_allocate(Kts,max(nPs,1),nXT,label='Kts')
    if (nPs > 0) then
      Kts(1:nPs,:) = Kt(pLo:pHi,:)
      ! rows pLo..pHi of B = CK - 1/2 Kt Cg
      call dgemm_('N','N',nPs,m,nXT,-Half,Kts,max(nPs,1),Cg,nXT,One,Bm(pLo,1),nXT)
    end if
    call mma_deallocate(Kts)
  end if
  call mma_maxDBLE(MaxMem)
  gq = max(1,min(n,(MaxMem/3)/max(1,m*nO)))
  call mma_allocate(Yb,m,nO*gq,label='YbS')
  do Q0=1,n,gq
    Q1 = min(n,Q0+gq-1)
    r0 = nO*(Q0-1)          ! rows (g,P), P >= Q0: columns r0+1..m of Cg
    c0 = nO*(Q0-1)          ! columns (h,Q), Q = Q0..Q1
    nRow = m-r0
    nCol = nO*(Q1-Q0+1)
    if (nPs > 0) then
      if (KerIsCoul) then
        call dgemm_('T','N',nRow,nCol,nPs,One,Cg(pLo,r0+1),nXT,Cg(pLo,c0+1),nXT,Zero,Yb,m)
      else
        call dgemm_('T','N',nRow,nCol,nPs,One,Cg(pLo,r0+1),nXT,Bm(pLo,c0+1),nXT,Zero,Yb,m)
        call dgemm_('T','N',nRow,nCol,nPs,One,Bm(pLo,r0+1),nXT,Cg(pLo,c0+1),nXT,One,Yb,m)
      end if
    else
      Yb(1:nRow,1:nCol) = Zero
    end if
    ! scatter: R(idx(g),P,idx(h),Q) = Yb((g,P),(h,Q)) for P >= Q
!$omp parallel do private(Q,h,P,gi,k0,nr) schedule(dynamic)
    do Q=Q0,Q1
      nr = RP_Nr(Rp,Q)
      k0 = RP_Off(Rp,Q)
      do h=1,nO
        do P=Q,n
          do gi=1,nO
            Rp%Pk(k0+idx(gi)+nI*(P-Q)+nr*(idx(h)-1)) = Yb(nO*(P-1)+gi-r0,nO*(Q-Q0)+h)
          end do
        end do
      end do
    end do
!$omp end parallel do
  end do
  call mma_deallocate(Yb)
  call mma_deallocate(Cg)
  if (allocated(Bm)) call mma_deallocate(Bm)
  if (F12_Par()) call F12_GSum(Rp%Pk,size(Rp%Pk,kind=iwp))
  call Tim(5)

end subroutine F12_DF_Block_Sym

! release the kept Coulomb three-center integrals (B3Kept)
subroutine Drop_B3()
  if (B3Kept) then
    if (allocated(B3b)) call mma_deallocate(B3b)
    if (allocated(PosB)) call mma_deallocate(PosB)
  end if
  B3Kept = .false.
  nB3Kept = 0
end subroutine Drop_B3

! Y <- Y + Y^T
subroutine Sym_Add(Y,n)
  integer(kind=iwp), intent(in) :: n
  real(kind=wp), intent(inout) :: Y(n,n)
  integer(kind=iwp) :: i, j
  real(kind=wp) :: t
  do j=1,n
    Y(j,j) = Two*Y(j,j)
    do i=j+1,n
      t = Y(i,j)+Y(j,i)
      Y(i,j) = t
      Y(j,i) = t
    end do
  end do
end subroutine Sym_Add

! accumulate wall time since the last call in TimDF(k) (k = 0: reset the clock)
subroutine Tim(k)
  integer(kind=iwp), intent(in) :: k
  real(kind=wp) :: Cpu, Wall
  real(kind=wp), save :: T0 = Zero
  call CWTime(Cpu,Wall)
  if (k > 0) TimDF(k) = TimDF(k)+Wall-T0
  T0 = Wall
end subroutine Tim

! release all DF data and the kept integral environment; prints the timers
subroutine F12_DF_Free()
  call F12_DF_CloseK2()
  call Drop_B3()
  if (sum(TimDF) > Zero) then
    write(u6,'(6x,a,5f9.2)') 'F12 DF wall times (s): integrals, metric, half-transf., J/K, blocks:',TimDF(:)
    if (nPairTot > 0) write(u6,'(6x,a,i10,a,i10)') 'F12 DF: shell pairs skipped (overlap screening):',nPairSkip,' of',nPairTot
  end if
  TimDF(:) = Zero
  nPairSkip = 0
  nPairTot = 0
  if (allocated(AHg)) call mma_deallocate(AHg)
  if (allocated(AHK)) call mma_deallocate(AHK)
  if (allocated(Kt)) call mma_deallocate(Kt)
  if (allocated(M2)) call mma_deallocate(M2)
  if (allocated(AHalf)) call mma_deallocate(AHalf)
end subroutine F12_DF_Free

! release the integral environment kept between the DF passes
subroutine F12_DF_CloseK2()
  if (K2Open) then
    call Term_Ints()
    K2Open = .false.
  end if
end subroutine F12_DF_CloseK2

! Two- and three-center integrals of the kernel in basis mode 'ALL'
! (valence, ABS, RI aux, dummy shell). With H: M2 = (P|K|Q) and the
! half-transformed H(P,i,b) = sum_a (P|K|ab) CO(a,i); with wJ/FJ (no H):
! FJ(c,d) = sum_P (P|K|cd) wJ(P) (no two-center integrals).
subroutine Eval_DF(UseF12,DoM2,CO,nO,H,wJ,FJ,OBSOnly,KeepB3)

  use iSD_data, only: iSD
  use Basis_Info, only: dbsc, iCnttp_Dummy, Shells
  use Symmetry_Info, only: nIrrep
  use SOAO_Info, only: iAOtSO
  use F12_Kernel_Data, only: iKernel, nGem

  logical(kind=iwp), intent(in) :: UseF12, DoM2
  integer(kind=iwp), intent(in) :: nO
  real(kind=wp), intent(in) :: CO(nUT,nO)
  real(kind=wp), intent(out), optional :: H(nXT,nO,nUT)
  real(kind=wp), intent(in), optional :: wJ(nXT)
  real(kind=wp), intent(inout), optional :: FJ(nUT,nUT)
  logical(kind=iwp), intent(in), optional :: OBSOnly, KeepB3
  integer(kind=iwp) :: i, iAO, ib, iBas, iCmp, iCnttp, iDum, iS, iTsk, j, jS, jS0, jS1, k, kS, lS, MaxMem, nB, nBMax, nSkal, r
  real(kind=wp) :: aK, aL, Cmax, Cpu0, Cpu1, CutSav(2), mu, R2, TInt(1), Wall0, Wall1
  logical(kind=iwp) :: Keep, Par, SkipABS
  integer(kind=iwp), allocatable :: Cat(:), nPSh(:), PList(:,:)
  real(kind=wp), allocatable :: COm(:,:), Fv(:), T(:,:), wB(:), wJm(:)
  logical(kind=iwp), allocatable :: IsABS(:), PairOK(:,:)
  integer(kind=iwp), external :: iPrintLevel

  SkipABS = .false.
  if (present(OBSOnly)) SkipABS = OBSOnly
  Keep = .false.
  if (present(KeepB3)) Keep = KeepB3
  call Drop_B3()
  call F12_Int_Open(F12_Store_DF,'ALL    ',CutSav)
  call Nr_Shells(nSkal)
  ! shell categories, auxiliary function lists per auxiliary shell
  call mma_allocate(Cat,nSkal,label='Cat')
  call mma_allocate(nPSh,nSkal,label='nPSh')
  call mma_allocate(IsABS,nSkal,label='IsABS')
  IsABS(:) = .false.
  nPSh(:) = 0
  iDum = 0
  nBMax = 0
  do iS=1,nSkal
    iCnttp = iSD(13,iS)
    if (iCnttp == iCnttp_Dummy) then
      Cat(iS) = 2
      iDum = iS
    else if (dbsc(iCnttp)%Aux .and. (.not. dbsc(iCnttp)%ABS)) then
      Cat(iS) = 1
      nPSh(iS) = iSD(2,iS)*iSD(3,iS)*nIrrep
    else if (dbsc(iCnttp)%ABS .and. SkipABS) then
      Cat(iS) = 3            ! ABS shell, not needed
    else
      Cat(iS) = 0
      IsABS(iS) = dbsc(iCnttp)%ABS
    end if
    nBMax = max(nBMax,nPSh(iS))
  end do
  if (iDum /= nSkal) then
    write(u6,*) 'F12_DF: the dummy shell is not the last shell',iDum,nSkal
    call Abend()
  end if
  call mma_allocate(PList,nBMax,nSkal,label='PList')
  PList(:,:) = 0
  do iS=1,nSkal
    if (Cat(iS) /= 1) cycle
    iCmp = iSD(2,iS)
    iBas = iSD(3,iS)
    iAO = iSD(7,iS)
    k = 0
    do i=1,iCmp
      do j=0,nIrrep-1
        r = iAOtSO(iAO+i,j)
        if (r <= 0) cycle
        do ib=0,iBas-1
          k = k+1
          PList(k,iS) = iUnion(j,r+ib)-nUT
        end do
      end do
    end do
    nPSh(iS) = k
  end do
  ! overlap screening of the union shell pairs (C1 only); pairs of two ABS
  ! shells only contribute to J (the half transformation runs over OBS
  ! orbitals)
  call mma_allocate(PairOK,nSkal,nSkal,label='PairOK')
  PairOK(:,:) = .true.
  if (.not. (present(wJ) .or. Keep)) then
    do kS=1,nSkal
      do lS=1,nSkal
        if (IsABS(kS) .and. IsABS(lS)) PairOK(kS,lS) = .false.
      end do
    end do
  end if
  if (nIrrep == 1) then
    do kS=1,nSkal
      if (Cat(kS) /= 0) cycle
      do lS=1,kS
        if (Cat(lS) /= 0) cycle
        aK = minval(Shells(iSD(0,kS))%Expn(1:iSD(5,kS)))
        aL = minval(Shells(iSD(0,lS))%Expn(1:iSD(5,lS)))
        mu = aK*aL/(aK+aL)
        R2 = sum((dbsc(iSD(13,kS))%Coor(:,iSD(14,kS))-dbsc(iSD(13,lS))%Coor(:,iSD(14,lS)))**2)
        Cmax = exp(-mu*R2)
        PairOK(kS,lS) = PairOK(kS,lS) .and. (Cmax >= ThrPair)
        PairOK(lS,kS) = PairOK(kS,lS)
        if (present(H)) then
          nPairTot = nPairTot+1
          if (.not. PairOK(kS,lS)) nPairSkip = nPairSkip+1
        end if
      end do
    end do
  end if
  ! k2 data of the integral environment first: the batch buffer below is
  ! sized from the memory left after it
  if (.not. K2Open) then
    call Setup_Ints(nSkal,.false.,Zero,.false.,.false.)
    K2Open = .true.
  end if
  ! batch buffer: as many auxiliary functions as fit into 1/3 of the memory
  call mma_maxDBLE(MaxMem)
  nB = max(nBMax,min(nXT,(MaxMem/3)/max(1,nUT*nUT)))
  ! MPI: the same batches on all processes (the free memory differs)
  if (Is_Real_Par() .and. (nProcs > 1)) call GAIGOP_SCAL(nB,'min')
  call mma_allocate(B3b,nB,nUT,nUT,label='B3b')
  call mma_allocate(PosB,nXT,label='PosB')
  Keep = Keep .and. (nB >= nXT)
  ! MPI: the quartets are distributed over the processes by a key of their
  ! shell indices (independent of the batches, whose size depends on the
  ! free memory of each process); the (linear) results H, M2, FJ are
  ! summed at the end; the Coulomb three-center integrals are then not
  ! kept (J by a second, distributed pass)
  Par = Is_Real_Par() .and. (nProcs > 1)
  if (Par) Keep = .false.
  ! MPI: the orbitals (and the fitted density) of the master on all
  ! processes: degenerate orbitals may differ between the processes by a
  ! rotation, and partial results with different orbitals do not add up
  ! (benzene: 1e-5 errors in H, wrong Fock matrix)
  call mma_allocate(COm,nUT,nO,label='COm')
  COm(:,:) = CO(:,:)
  if (Par) call F12_Bcast(COm,size(COm,kind=iwp))
  call mma_allocate(wJm,nXT,label='wJm')
  wJm(:) = Zero
  if (present(wJ)) then
    wJm(:) = wJ(:)
    if (Par) call F12_Bcast(wJm,size(wJm,kind=iwp))
  end if
  if (DoM2) then
    if (allocated(M2)) call mma_deallocate(M2)
    call mma_allocate(M2,nXT,nXT,label='M2')
    M2(:,:) = Zero
  end if
  if (present(H)) H(:,:,:) = Zero
  call mma_allocate(T,nB,nO,label='T')
  call mma_allocate(wB,nB,label='wB')
  call mma_allocate(Fv,nUT*nUT,label='Fv')
  Fv(:) = Zero

  if (UseF12) call F12_Hooks(.true.)
  call CWTime(Cpu0,Wall0)

  ! two-center integrals (dummy,P|dummy,Q)
  if (DoM2) then
    TwoCenter = .true.
    do jS=1,nSkal
      if (Cat(jS) /= 1) cycle
      do lS=1,jS
        if (Cat(lS) /= 1) cycle
        iTsk = nTri_Elem(jS-1)+lS
        if (Par .and. (mod(iTsk,nProcs) /= MyRank)) cycle
        TInt(1) = Zero
        call Eval_IJKL(iDum,jS,iDum,lS,TInt,1)
      end do
    end do
    TwoCenter = .false.
  end if

  ! three-center integrals (dummy,P|a,b) in batches of auxiliary shells
  jS0 = 1
  do while (jS0 <= nSkal)
    ! collect a batch jS0..jS1
    PosB(:) = 0
    k = 0
    jS1 = jS0-1
    do jS=jS0,nSkal
      if (Cat(jS) == 1) then
        if (k+nPSh(jS) > nB) exit
        do i=1,nPSh(jS)
          PosB(PList(i,jS)) = k+i
        end do
        k = k+nPSh(jS)
      end if
      jS1 = jS
    end do
    if (k > 0) then
      B3b(:,:,:) = Zero
      do jS=jS0,jS1
        if (Cat(jS) /= 1) cycle
        do kS=1,nSkal
          if (Cat(kS) /= 0) cycle
          do lS=1,kS
            if (Cat(lS) /= 0) cycle
            if (.not. PairOK(kS,lS)) cycle
            iTsk = nTri_Elem(kS-1)+lS+jS
            if (Par .and. (mod(iTsk,nProcs) /= MyRank)) cycle
            TInt(1) = Zero
            call Eval_IJKL(iDum,jS,kS,lS,TInt,1)
          end do
        end do
      end do
      ! process the batch
      if (present(H)) then
        ! H(P,i,b) = sum_a B3b(p,a,b) CO(a,i)
        ! (the first k rows of the nB-row slab: leading dimension nB, no copy)
        do ib=1,nUT
          call dgemm_('N','N',k,nO,nUT,One,B3b(:,:,ib),nB,COm,nUT,Zero,T,nB)
          do i=1,nXT
            if (PosB(i) > 0) H(i,:,ib) = H(i,:,ib)+T(PosB(i),:)
          end do
        end do
      end if
      if (present(wJ)) then
        do i=1,nXT
          if (PosB(i) > 0) wB(PosB(i)) = wJm(i)
        end do
        call dgemv_('T',k,nUT*nUT,One,B3b,nB,wB,1,One,Fv,1)
      end if
    end if
    jS0 = jS1+1
  end do
  if (Par) then
    if (present(H)) call F12_GSum(H,size(H,kind=iwp))
    if (DoM2) call F12_GSum(M2,size(M2,kind=iwp))
    if (present(wJ)) call F12_GSum(Fv,size(Fv,kind=iwp))
  end if
  if (present(FJ)) FJ(:,:) = reshape(Fv,[nUT,nUT])
  call CWTime(Cpu1,Wall1)
  if (iPrintLevel(-1) >= 3) write(u6,'(6x,a,i3,a,i5,a,f9.2,a)') 'F12_DF: integral pass, kernel',iKernel,', nGem',nGem,':', &
                                                                Wall1-Wall0,' s'

  ! the integral environment stays (K2Open), but the integral scratch
  ! (Sew_Scr, all free memory, reallocated by Eval_IJKL) is released
  call RlsMem_Ints()
  call mma_deallocate(COm)
  call mma_deallocate(wJm)
  call mma_deallocate(Fv)
  call mma_deallocate(wB)
  call mma_deallocate(T)
  if (Keep) then
    B3Kept = .true.
    nB3Kept = nB
  else
    call mma_deallocate(PosB)
    call mma_deallocate(B3b)
  end if
  call mma_deallocate(PairOK)
  call mma_deallocate(PList)
  call mma_deallocate(nPSh)
  call mma_deallocate(IsABS)
  call mma_deallocate(Cat)
  call F12_Int_Close(UseF12,CutSav)

end subroutine Eval_DF

! integral environment of the F12 passes (Eval_DF, F12_Eval_All): no
! screening (CutInt = ThrInt = 1e-30, the old values returned in CutSav),
! plain integrals (no Fock build, no discarding), Int_PostProcess =>
! PostProc, basis mode Mode, iSD set up; F12_Int_Close undoes it (and
! switches the F12 Rys hooks off if UseF12).
! The k2 setup (Setup_Ints -> DrvK2 -> K2Loop) references DeDe even without
! a Fock build; MBPT2 and CASPT2 have none, so a dummy is allocated here as
! in Seward and Alaska.
subroutine F12_Int_Open(PostProc,Mode,CutSav)
  procedure(int_wrout) :: PostProc
  character(len=*), intent(in) :: Mode
  real(kind=wp), intent(out) :: CutSav(2)
  CutSav(:) = [CutInt,ThrInt]
  CutInt = 1.0e-30_wp
  ThrInt = 1.0e-30_wp
  DoIntegrals = .true.
  DoFock = .false.
  FckNoClmb = .false.
  FckNoExch = .false.
  ExFac = One
  Thize = Zero
  PreSch = .false.
  Disc_Mx = Zero
  Disc = Zero
  Int_PostProcess => PostProc
  if (.not. allocated(DeDe)) then
    call mma_allocate(DeDe,[-1,-1],label='DeDe') ! Dummy allocation
    OwnDeDe = .true.
  end if
  call Set_Basis_Mode(Mode)
  call Setup_iSD()
end subroutine F12_Int_Open

! undo F12_Int_Open (CutSav as returned by it); F12 hooks off if UseF12
subroutine F12_Int_Close(UseF12,CutSav)
  logical(kind=iwp), intent(in) :: UseF12
  real(kind=wp), intent(in) :: CutSav(2)
  call Free_iSD()
  call Init_Int_Options()
  nullify(Int_PostProcess)
  if (OwnDeDe) then
    call mma_deallocate(DeDe)
    OwnDeDe = .false.
  end if
  if (UseF12) call F12_Hooks(.false.)
  call Set_Basis_Mode('Valence')
  CutInt = CutSav(1)
  ThrInt = CutSav(2)
end subroutine F12_Int_Close

! global sum over the MPI processes (no-op in serial runs), in chunks of
! 2**20 values (ga_dgop allocates a buffer of the size of the message)
subroutine F12_GSum(A,n)
  integer(kind=iwp), intent(in) :: n
  real(kind=wp), intent(inout) :: A(n)
  integer(kind=iwp) :: i0
  integer(kind=iwp), parameter :: nChunk = 2**20
  do i0=1,n,nChunk
    call GADGOP(A(i0),min(nChunk,n-i0+1),'+')
  end do
end subroutine F12_GSum

! the array of the master process on all processes (zero elsewhere + sum)
subroutine F12_Bcast(A,n)
  integer(kind=iwp), intent(in) :: n
  real(kind=wp), intent(inout) :: A(n)
  if (.not. (Is_Real_Par() .and. (nProcs > 1))) return
  if (MyRank /= 0) A(:) = Zero
  call F12_GSum(A,n)
end subroutine F12_Bcast

! restrict the kept Coulomb half-transformed integrals to the orbitals
! CO W (W: nO x nG; e.g. the geminal-generating orbitals), so that F12
! kernel passes with CO W find the matching Coulomb part of the robust fit
subroutine F12_DF_Restrict(W,nG)
  real(kind=wp), contiguous, intent(in) :: W(:,:)
  integer(kind=iwp), intent(in) :: nG
  integer(kind=iwp) :: b, nO
  real(kind=wp), allocatable :: Tm(:,:,:)
  if (.not. allocated(AHg)) return
  nO = size(AHg,2,kind=iwp)
  call mma_allocate(Tm,nXT,nG,nUT,label='AHgR')
  do b=1,nUT
    ! W(1:nO,1:nG) through the leading dimension of W (no copy)
    call dgemm_('N','N',nXT,nG,nO,One,AHg(:,:,b),nXT,W,size(W,1,kind=iwp),Zero,Tm(:,:,b),nXT)
  end do
  call mma_deallocate(AHg)
  call move_alloc(Tm,AHg)
end subroutine F12_DF_Restrict

! parallel run (more than one MPI process)?
function F12_Par() result(Par)
  logical(kind=iwp) :: Par
  Par = Is_Real_Par() .and. (nProcs > 1)
end function F12_Par

! contiguous share lo..hi of the index range 1..n for this process
! (serial: 1..n; an empty share has hi = lo-1)
subroutine F12_Slice(n,lo,hi)
  integer(kind=iwp), intent(in) :: n
  integer(kind=iwp), intent(out) :: lo, hi
  integer(kind=iwp) :: m, r
  if (.not. F12_Par()) then
    lo = 1
    hi = n
    return
  end if
  m = n/nProcs
  r = mod(n,nProcs)
  lo = MyRank*m+min(MyRank,r)+1
  hi = lo+m-1
  if (MyRank < r) hi = hi+1
end subroutine F12_Slice

! (dummy,P|a,b) -> B3b(PosB(P),a,b), (dummy,P|dummy,Q) -> M2(P,Q), whatever
! the order of the four shells chosen by Eval_IJKL (dummy index 0, RI
! auxiliary indices > nUT). The kind of a position (dummy, auxiliary,
! union function) is the same for all functions of its shell, so it is
! determined once per block from the start indices.
subroutine Act_DF(XInt,nRow,nCol,iCol,i0,j0,k0,l0,iBas,jBas,kBas,lBas)
  integer(kind=iwp), intent(in) :: nRow, nCol, iCol, i0, j0, k0, l0, iBas, jBas, kBas, lBas
  real(kind=wp), intent(in) :: XInt(nRow,nCol)
  integer(kind=iwp) :: i, iKind, ip_, j, k, l, m, n, n0(4), nD, nP, nV, pP(4), pV(4), x(4)
  real(kind=wp) :: A
  n0(:) = [i0,j0,k0,l0]
  nD = 0
  nP = 0
  nV = 0
  do m=1,4
    if (n0(m) == 0) then
      nD = nD+1
    else if (n0(m) > nUT) then
      nP = nP+1
      pP(nP) = m
    else
      nV = nV+1
      pV(nV) = m
    end if
  end do
  ! kind of block: 1 three-center (dummy,P|a,b), 2 two-center (dummy,P|dummy,Q)
  iKind = 0
  if ((nD == 1) .and. (nP == 1) .and. (nV == 2) .and. (.not. TwoCenter)) then
    iKind = 1
  else if ((nD == 2) .and. (nP == 2)) then
    iKind = 2
  else
    write(u6,*) 'F12_DF: unexpected quartet',n0(:)
    call Abend()
  end if
  n = 0
  do l=0,lBas-1
    x(4) = l
    do k=0,kBas-1
      x(3) = k
      do j=0,jBas-1
        x(2) = j
        do i=0,iBas-1
          x(1) = i
          n = n+1
          A = XInt(n,iCol)
          if (iKind == 1) then
            ip_ = PosB(n0(pP(1))+x(pP(1))-nUT)
            if (ip_ == 0) then
              write(u6,*) 'F12_DF: auxiliary function outside the batch',n0(pP(1))+x(pP(1))-nUT
              call Abend()
            end if
            B3b(ip_,n0(pV(1))+x(pV(1)),n0(pV(2))+x(pV(2))) = A
            B3b(ip_,n0(pV(2))+x(pV(2)),n0(pV(1))+x(pV(1))) = A
          else
            M2(n0(pP(1))+x(pP(1))-nUT,n0(pP(2))+x(pP(2))-nUT) = A
            M2(n0(pP(2))+x(pP(2))-nUT,n0(pP(1))+x(pP(1))-nUT) = A
          end if
        end do
      end do
    end do
  end do
end subroutine Act_DF

! Int_PostProcess target of the F12 integral passes (interface int_wrout):
! the SO/AO integral block of one shell quartet to Act_DF via F12_SO_Blocks
subroutine F12_Store_DF( &
#                       define _CALLING_
#                       include "int_wrout_interface.fh"
                       )

  use F12_SO_Blocks_Mod, only: F12_SO_Blocks

# include "int_wrout_interface.fh"

# include "macros.fh"
  unused_var(iSOSym)
  unused_var(TInt)

  call F12_SO_Blocks(ijkl,AOInt,SOInt,nSOint,mSym,nSD,iSD4,Act_DF)

end subroutine F12_Store_DF

end module F12_DF
