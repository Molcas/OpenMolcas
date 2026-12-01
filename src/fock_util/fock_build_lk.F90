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
! Copyright (C) Francesco Aquilante                                    *
!               2026, Roland Lindh                                     *
!***********************************************************************

!***********************************************************************
! Module Fock_Build_LK_Mod: the Cholesky/RI LK backend of Fock_Build (module Fock_Builder).
!
!   F(m) = F(m) + sum_i cJ(m,i)*J[D_i] + cK(m,i)*K[D_i]
!
!   J[D](a,b) = sum_J L(ab,J) V(J),  V(J) = sum_cd L(cd,J) D(c,d)       (DAO of D_i)
!   K[D](a,b) = sum_J sum_k L(ak,J) L(bk,J),  L(ak,J) = sum_c L(ac,J) X(c,k)   (D = X X^T)
!
! with the exchange by the local-exchange (LK) algorithm (Aquilante, Pedersen, Lindh,
! J. Chem. Phys. 126, 194106 (2007)); kernels in Cho_LK_Kernels, scatter in Cho_LK_Map.
! This is the former CHO_LK_SCF driver (F. Aquilante), generalised to any number of densities
! and outputs: J is computed for the densities with a nonzero cJ column (in the same pass over
! the vectors, one column of Drs/Frs each), K for those with a nonzero cK column. A K density
! that contributes to one output only gets its factor inside the kernels (as before); otherwise
! K is computed with factor 1 and added to each output with its factor.
! Current scope (checked by Fock_Build): Sym = 1, symmetric densities (Y absent), outputs in
! TRI storage, no extras, no SymK.
!***********************************************************************

module Fock_Build_LK_Mod

implicit none
private

public :: Fock_Build_LK

contains

!***********************************************************************
subroutine Fock_Build_LK(rc,Dens,F,cJ,cK,Opt,Ext)
! LK backend: see the module header. Arguments as for Fock_Build (all checked there):
!   rc      (out)    Fock_OK, or Fock_ErrIO if the Cholesky vectors could not be read
!   Dens    (in)     the densities (DAO for J, X/nX for K)
!   F       (inout)  the outputs (TRI), incremented
!   cJ, cK  (in)     coefficients (size(F),size(Dens))
!   Opt     (in)     LK screening (nScreen, dmpk, dFmat, LKExactBound), threads, timing
!   Ext     (inout)  optional extras; supported: one Ext_IntPWXY and any number of Ext_IntJK2
!                    (their Res are overwritten)
!   rc may also be Fock_ErrMem (the Ext_IntJK2 accumulators do not fit, message on u6)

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
! Copyright (C) Francesco Aquilante                                    *
!***********************************************************************

  use Cholesky, only: iiBstR, IndRed, InfVec, MaxRed, nBas, nBasSh, nDimRS, nnBstR, nnBstRT, nnShl, nnShl_tot, nShell, nSym, &
                      NumCho, NumChT, timings
  use Symmetry_Info, only: Mul
  use Index_Functions, only: iTri, nTri_Elem
  use Fock_util_global, only: Estimate, Update
  use Data_Structures, only: DSBA_Type, NDSBA_Type, SBA_Type, twxy_Type, V1
  use Fock_Types, only: Ext_IntJK2, Ext_IntPWXY, Fock_Dens, Fock_ErrIO, Fock_ErrMem, Fock_Extra, Fock_Extra_Size, Fock_Extra_Work, &
                        Fock_JK2_MemFrac, Fock_nThreads, Fock_OK, Fock_Opt
  use Cho_JK2, only: JK2_Acc_Type, JK2_AccJ, JK2_AccK, JK2_Free, JK2_Init, JK2_RS_Begin, JK2_RS_End, JK2_Tra, mma_allocate, &
                     mma_deallocate
  use Cho_PWXY, only: PWXY_Acc, PWXY_Tra
  use Cho_LK_Map, only: LK_GetShFull, LK_Map_Build, LK_Map_Free, LK_Map_nInt_per_RS, LK_Map_Type
  use Cho_LK_Kernels, only: LK_Act_Vecs, LK_Exch_Block, LK_Thr_Size, LK_Work_Block, LK_Work_Check, LK_Work_Init, LK_Work_Type, &
                            mma_allocate, mma_deallocate
  use Cholesky_Structures, only: Allocate_DT, Deallocate_DT, L_Full_Type
# ifdef _MOLCAS_MPP_
  use Para_Info, only: Is_Real_Par, nProcs
# endif
  use BLAS_wrappers, only: dgemv_
  use stdalloc, only: mma_allocate, mma_deallocate, mma_maxDBLE
  use Constants, only: Zero, One
  use Definitions, only: wp, iwp, u6

  integer(kind=iwp), intent(out) :: rc
  type(Fock_Dens), intent(in) :: Dens(:)
  type(DSBA_Type), intent(inout) :: F(:)
  real(kind=wp), intent(in) :: cJ(:,:), cK(:,:)
  type(Fock_Opt), intent(in) :: Opt
  type(Fock_Extra), intent(inout), optional :: Ext(:)
  ! LKW: the state passed to the LK kernels (module Cho_LK_Kernels); Map: the map of the current
  ! reduced set into L_Full (module Cho_LK_Map). iKD, iJD: the K densities (nonzero cK column) and
  ! the J densities (nonzero cJ column); per K density the thresholds tau, thrv, xtau, the factor in
  ! the kernels fXK and the exchange KLT (shell-pair blocked, see the fold at the end); KFold(output,
  ! K density): the factor of the fold. The last index of Ylk, MLk, SumAClk, Indx, InL, MLs, KeepL is
  ! the MO set (one set here). ThrI, ThrR: per-thread scratch of the kernels (one column per thread,
  ! LK_Work_Init). The (pw|xy) extra: iPW its index in Ext (0: none), Scr (wa|xy) of the current
  ! vector symmetry, Laq and Lxy the half and fully transformed active vectors of a batch, nnA the
  ! active pair dimensions. The Ext_IntJK2 extras: iJK their indices in Ext, JKA the accumulators
  ! (module Cho_JK2), Lat the transposed half-transformed vectors of a batch, mJK and mJKrs the memory
  ! per vector and per reduced-set element. The arrays in the target statement are accessed by the
  ! kernels through the pointers in LKW.
  integer(kind=iwp) :: i, ia, iab, iabg, iag, iaSh, ib, iBatch, ibg, ibSh, iE, ik, iLoc, ioffa, iOffAB, ioffb, iP0(8), iPW, irc, &
                       ired1, IREDC, iS, iShp, iSwap, ISYM, iSyma, IVEC2, iVrs, iX, jDen, jK, jK_a, JNUM, JNUM_Alloc, JRED, JRED1, &
                       JRED2, jrs, jSym, jvc, JVEC, k, krs, kscreen, kSym, l, LFULL(2), LKsh, LKshp, LREAD, lSym, LWORK, m, mAct, &
                       MaxB, MaxRedT, MaxVecPerBatch, mJK, mJKrs, Mmax, mrs, mTvec, MUSED, MxBasSh, myJRED2, nBatch, nJD, nJK, &
                       nKD, nKSym(8), nnA(8,8), nNeed, nnO, nOMax, nOut, nRes, nRS, nThr, NumCV, NUMV, NumVT, nVec, nVrs
  real(kind=wp) :: Fact, fcorr, fK, LKThr, SKsh, talloc(2), TCA1, TCA2, TCC1, TCC2, TCI1, TCI2, TCO1, TCO2, tcoul(2), TCR1, TCR2, &
                   TCS1, TCS2, TCX1, TCX2, texch(2), tgsf(2), tintg(2), tjk(2), tmotr(2), torb(2), TOTCPU, TOTCPU1, TOTCPU2, &
                   TOTWALL, TOTWALL1, TOTWALL2, tread(2), tscrn(2), TWA1, TWA2, TWC1, TWC2, TWI1, TWI2, TWO1, TWO2, TWR1, TWR2, &
                   TWS1, TWS2, TWX1, TWX2
  logical(kind=iwp) :: DoScreen, DoTraInt
  character(len=50) :: CFmt
  type(NDSBA_type) :: DiaH
  type(L_Full_Type), target :: L_Full
  type(LK_Map_Type) :: Map
  type(LK_Work_Type) :: LKW
  type(SBA_Type) :: Laq, Lat, Lxy
  type(twxy_Type) :: Scr
# ifdef _DEBUGPRINT_
  logical(kind=iwp) :: Debug
# endif
# ifdef _MOLCAS_MPP_
  integer(kind=iwp) :: myJRED1, n1, NNBSTMX, ntv0
  real(kind=wp), allocatable :: DiagJ(:)
# endif
  integer(kind=iwp), allocatable :: iJD(:), iJK(:), iKD(:), Indx(:,:,:), iOffLab(:), iShp_rs(:), kOff(:,:), kOffSh(:,:), &
                                    nnBfShp(:,:), nOrb(:,:), ThrI(:,:)
  real(kind=wp), allocatable, target :: LabBig(:)
  real(kind=wp), allocatable :: AbsC(:,:), CutV(:,:), Diag(:), Drs(:,:), Faa(:,:), FaaB(:,:), Fia(:,:), Frs(:,:), fXK(:), &
                                KBuf(:,:), KFold(:,:), Lrs(:,:), MLk(:,:,:), MLs(:,:,:), SumAClk(:,:,:), SvShp(:,:), tau(:), &
                                ThrR(:,:), thrv(:), tThr(:,:,:), VJ(:), xtau(:), Ylk(:,:,:)
  logical(kind=iwp), allocatable :: InL(:,:,:), KeepL(:,:,:)
  type(V1), allocatable :: LabP(:,:)
  type(DSBA_Type), allocatable :: KLT(:)
  type(JK2_Acc_Type), allocatable, target :: JKA(:)
  target :: AbsC, CutV, Faa, FaaB, Fia, Indx, InL, iOffLab, iShp_rs, KeepL, kOffSh, LabP, MLk, MLs, nnBfShp, SumAClk, SvShp, ThrI, &
    ThrR, tThr, Ylk
  real(kind=wp), parameter :: FactCI = One
  character(len=*), parameter :: SECNAM = 'Fock_Build_LK'
  integer(kind=iwp), external :: Cho_LK_MaxVecPerBatch
  real(kind=wp), external :: Cho_LK_ScreeningThreshold

# include "warnings.h"

  !***********************************************************************
# ifdef _DEBUGPRINT_
  Debug = .false. ! to avoid double printing in SCF-debug
# endif

  IREDC = -1 ! unknown reduced set

  iLoc = 3 ! use scratch location in reduced index arrays

  ! K and J densities, and the factors: a K density feeding a single output gets its factor
  ! inside the kernels (fXK) and is folded with 1, otherwise fXK = 1 and the fold has the factor
  nOut = size(F)
  iPW = 0
  if (present(Ext)) then
    do i=1,size(Ext)
      if (Ext(i)%Kind == Ext_IntPWXY) iPW = i
    end do
  end if
  if (iPW > 0) call set_nnA(nSym,Ext(iPW)%nA,nnA)
  nJK = 0
  if (present(Ext)) nJK = count(Ext(:)%Kind == Ext_IntJK2)
  call mma_allocate(iJK,max(nJK,1),Label='iJK')
  call mma_allocate(JKA,max(nJK,1),Label='JKA')
  tjk(:) = Zero ! time for the Ext_IntJK2 integrals
  if (nJK > 0) then
    nJK = 0
    do i=1,size(Ext)
      if (Ext(i)%Kind == Ext_IntJK2) then
        nJK = nJK+1
        iJK(nJK) = i
      end if
    end do
    ! memory check (the rule of Fock_Builder): Res + accumulators of all JK2 extras at most
    ! Fock_JK2_MemFrac of the free memory before Res was allocated (the accumulators are held over
    ! the whole pass, the rest is for the vectors)
    nNeed = 0
    nRes = 0
    do iX=1,nJK
      nNeed = nNeed+Fock_Extra_Work(Ext(iJK(iX)),nBas)
      nRes = nRes+Fock_Extra_Size(Ext(iJK(iX)))
    end do
    call mma_maxDBLE(LWORK)
    if (real(nNeed+nRes,kind=wp) > Fock_JK2_MemFrac*real(LWORK+nRes,kind=wp)) then
      write(u6,*) SECNAM//': not enough memory for the Ext_IntJK2 results and accumulators'
      write(u6,*) ' needed (words) = ',nNeed+nRes,', free (incl. Res) = ',LWORK+nRes,', allowed fraction = ',Fock_JK2_MemFrac
      write(u6,*) ' Pass fewer pairs per call (the u range, Ext%iU0 / nA) or increase MOLCAS_MEM.'
      rc = Fock_ErrMem
      call mma_deallocate(iJK)
      call mma_deallocate(JKA)
      return
    end if
    do iX=1,nJK
      call JK2_Init(JKA(iX),nSym,Ext(iJK(iX))%Pairs,Ext(iJK(iX))%nA,Ext(iJK(iX))%iU0,nBas)
    end do
  end if
  iP0(:) = 0 ! P holds only the orbitals p (no columns to skip)
  tintg(:) = Zero ! time for the (pw|xy) integrals
  nKD = count([(any(cK(:,i) /= Zero),i=1,size(Dens))])
  nJD = count([(any(cJ(:,i) /= Zero),i=1,size(Dens))])
  call mma_allocate(iKD,max(nKD,1),Label='iKD')
  call mma_allocate(iJD,max(nJD,1),Label='iJD')
  nKD = 0
  nJD = 0
  do i=1,size(Dens)
    if (any(cK(:,i) /= Zero)) then
      nKD = nKD+1
      iKD(nKD) = i
    end if
    if (any(cJ(:,i) /= Zero)) then
      nJD = nJD+1
      iJD(nJD) = i
    end if
  end do
  call mma_allocate(fXK,max(nKD,1),Label='fXK')
  call mma_allocate(KFold,nOut,max(nKD,1),Label='KFold')
  KFold(:,:) = Zero
  do jDen=1,nKD
    if (count(cK(:,iKD(jDen)) /= Zero) == 1) then
      m = maxloc(abs(cK(:,iKD(jDen))),1)
      fXK(jDen) = cK(m,iKD(jDen))
      KFold(m,jDen) = One
    else
      fXK(jDen) = One
      KFold(:,jDen) = cK(:,iKD(jDen))
    end if
  end do
  call mma_allocate(nOrb,8,max(nKD,1),Label='nOrb')
  call mma_allocate(kOff,8,max(nKD,1),Label='kOff')
  nOrb(:,:) = 0
  kOff(:,:) = 0
  call mma_allocate(tau,max(nKD,1),Label='tau')
  call mma_allocate(xtau,max(nKD,1),Label='xtau')
  call mma_allocate(thrv,max(nKD,1),Label='thrv')

  call CWTIME(TOTCPU1,TOTWALL1) !start clock for total time

  ! 1 --> CPU   2 --> Wall
  tread(:) = zero ! time read/transform vectors
  tcoul(:) = zero ! time for computing Coulomb
  texch(:) = zero ! time for computing Exchange
  tmotr(:) = zero ! time for the half-transf of vectors
  tscrn(:) = zero ! time for screening overhead
  tgsf(:) = zero  ! time in CHO_getShFull (included in exchange)
  talloc(:) = zero ! time for allocating L_Full and Lab
  torb(:) = zero  ! time of the (threaded) loop over orbitals

  ! ==================================================================

  ! Various offsets
  ! ----------------
  MaxB = nBas(1)
  do ISYM=2,NSYM
    MaxB = max(MaxB,nBas(iSym))
  end do

  !*************************************************
  nnO = 0
  do jDen=1,nKD

    do ISYM=1,NSYM

      nOrb(iSym,jDen) = Dens(iKD(jDen))%nX(iSym)

      kOff(iSym,jDen) = nnO

      nnO = nnO+nOrb(iSym,jDen)

    end do

  end do

  ! Define max number of vectors to be treated in core at once

  MaxVecPerBatch = Cho_LK_MaxVecPerBatch()

  ! Define the basic screening threshold

  LKThr = Cho_LK_ScreeningThreshold(Opt%dFmat)

  ! Adjust the damping according to the Abs(Max offDiag FMOmat)
  !tbp, may 2013: adjustment moved to Cho_LK_ScreeningThreshold
  fcorr = Opt%dmpk
  !tbp if (dFmat > zero) then
  !tbp   if (dFmat < 1.0e3_wp*LKThr) then
  !tbp     fcorr = dmpk*1.0e-2_wp
  !tbp   end if
  !tbp   if (dFmat <= LKThr) fcorr = fcorr*1.0e-2_wp
  !tbp end if

  ! screening thresholds of each K density, from its number of orbitals
  do jDen=1,nKD
    tau(jDen) = (LKThr/max(1,sum(nOrb(1:nSym,jDen))))*fcorr
  end do

  MaxRedT = MaxRed
  call GAIGOP_SCAL(MaxRedT,'+')
  if (Estimate) then
    do i=1,nKD
      tau(i) = tau(i)/MaxRedT
    end do
  end if

  ! threshold of the non-exact shell bound (Opt%LKExactBound = .false.)
  xtau(1:nKD) = sqrt(tau(1:nKD))

  ! Vector MO transformation screening thresholds
  NumVT = NumChT
  call GAIGOP_SCAL(NumVT,'+')
  do jDen=1,nKD
    thrv(jDen) = (sqrt(LKThr/(max(1,sum(nOrb(1:nSym,jDen)))*NumVT)))*fcorr
  end do

  call mma_allocate(DIAG,NNBSTRT(1),Label='DIAG')
  DIAG(:) = Zero

# ifdef _MOLCAS_MPP_
  if ((nProcs > 1) .and. Update .and. Is_Real_Par()) then
    NNBSTMX = 0
    do i=1,nSym
      NNBSTMX = max(NNBSTMX,NNBSTR(i,1))
    end do
    call mma_allocate(DiagJ,NNBSTMX,Label='DiagJ')
    DiagJ(:) = Zero
  end if
# endif

  ! *************** Read the diagonal integrals (stored as 1st red set)
  if (Update) call CHO_IODIAG(DIAG,2) ! 2 means "read"

  ! allocate memory for sqrt(D(a,b)) stored in full (squared) dim
  call Allocate_DT(DiaH,nBas,nBas,nSym)
  DiaH%A0(:) = Zero

  ! number of threads for the loop over orbitals
  nThr = Opt%nThr
  if (nThr < 1) nThr = Fock_nThreads()

  ! allocate memory for the abs(C(l)[k]) (one per thread)
  call mma_allocate(AbsC,[1,MaxB],[0,nThr-1],Label='AbsC')

  ! allocate memory for the Y(l)[k] vectors
  call mma_allocate(Ylk,MaxB,nnO,1,Label='Ylk')

  ! allocate memory for the ML[k] list of largest elements in significant shells
  call mma_allocate(MLk,nShell,nnO,1,Label='MLk')

  ! allocate memory for the list of  S:= sum_l abs(C(l)[k]) for each shell
  call mma_allocate(SumAClk,nShell,nnO,1,Label='SumAClk')

  ! allocate memory for the Index array
  call mma_allocate(Indx,[0,nShell],[1,nnO],[1,1],Label='Indx')

  ! allocate memory for kOffSh
  call mma_allocate(kOffSh,nShell,nSym,Label='kOffSh')

  ! allocate memory for nnBfShp
  call mma_allocate(nnBfShp,nnShl_tot,nSym,Label='nnBfShp')

  ! allocate memory for iShp_rs
  call mma_allocate(iShp_rs,nnShl_tot,Label='iShp_rs')

  ! allocate memory for the shell-pair Frobenius norm of the vectors
  call mma_allocate(SvShp,nnShl,2,Label='SvShp')

  ! *** Compute Shell Offsets ( MOs and transformed vectors)

  MxBasSh = 0

  do iSyma=1,nSym

    LKsh = 0

    do iaSh=1,nShell ! kOffSh(iSh,iSym)

      kOffSh(iaSh,iSyma) = LKsh

      LKsh = LKsh+nBasSh(iSyma,iaSh)

      MxBasSh = max(MxBasSh,nBasSh(iSyma,iaSh))

    end do

  end do

  ! allocate memory for the Diagonal of the Fock matrix
  call mma_allocate(Fia,[1,MxBasSh],[0,nThr-1],Label='Fia')
  call mma_allocate(Faa,[1,nShell],[0,nThr-1],Label='Faa')
  Fia(:,:) = Zero
  Faa(:,:) = Zero

  ! *** Determine S:= sum_l C(l)[k]^2  in each shell of C(a,k)
  do jDen=1,nKD
    do kSym=1,nSym
      do jK=1,nOrb(kSym,jDen)
        jK_a = jK+kOff(kSym,jDen)

        do iaSh=1,nShell

          SKsh = zero
          iS = kOffSh(iaSh,kSym)+1
          iE = kOffSh(iaSh,kSym)+nBasSh(kSym,iaSh)
          do ik=iS,iE
            SKsh = SKsh+Dens(iKD(jDen))%X%SB(kSym)%A2(ik,jK)**2
          end do

          SumAClk(iaSh,jK_a,1) = SKsh

        end do

      end do
    end do
  end do

  ! *** Compute Shell-pair Offsets in the K-matrix

  do iSyma=1,nSym

    LKshp = 0

    do iaSh=1,nShell

      do ibSh=1,iaSh

        iShp = nTri_Elem(iaSh-1)+ibSh

        nnBfShp(iShp,iSyma) = LKShp

        LKShp = LKShp+nBasSh(iSyma,iaSh)*nBasSh(iSyma,ibSh)-(1-min((iaSh-ibSh),1))*nTri_Elem(nBasSh(iSyma,iaSh)-1)

      end do

    end do

    nKSym(iSyma) = LKShp

  end do

  ! per-thread buffers for the exchange matrix and the timings
  if (nThr > 1) then
    call mma_allocate(KBuf,[1,maxval(nKSym(1:nSym))],[0,nThr-1],Label='KBuf')
    KBuf(:,:) = Zero
  end if
  JNUM_Alloc = 0
  call mma_allocate(tThr,[1,2],[1,3],[0,nThr-1],Label='tThr')
  tThr(:,:,:) = Zero
  nOMax = maxval(nOrb(1:nSym,1:max(nKD,1)))

  ! exchange of each K density (shell-pair blocked, folded into the outputs at the end)
  call Allocate_DT(KLT,nKD,nBas,nBas,nSym,aCase='TRI',Label='KLT')
  do jDen=1,nKD
    KLT(jDen)%A0(:) = Zero
  end do
  call mma_allocate(LabP,[1,nShell],[0,max(nOMax,nThr)],Label='LabP')
  call mma_allocate(ThrI,[1,max(nOMax,1)],[0,nThr-1],Label='ThrI')
  call mma_allocate(KeepL,[1,nShell],[0,max(nOMax,nThr)],[1,1],Label='KeepL')
  call mma_allocate(InL,[1,nShell],[1,max(nOMax,1)],[1,1],Label='InL')
  call mma_allocate(MLs,[1,nShell],[1,max(nOMax,1)],[1,1],Label='MLs')
  call mma_allocate(CutV,1,1,Label='CutV') ! the per-orbital cut is not used here (thrv)
  call mma_allocate(FaaB,[1,nShell],[1,max(nOMax,1)],Label='FaaB')
  call mma_allocate(iOffLab,nShell,Label='iOffLab')

  ! *** Mapping shell pairs from the full to the reduced set

  call Mk_iShp_rs(iShp_rs,nShell)

  ! *************** BIG LOOP OVER VECTORS SYMMETRY *******************
  do jSym=1,nSym

    NumCV = NumCho(jSym)
    call GAIGOP_SCAL(NumCV,'max')
    if (NumCV < 1) cycle

    JNUM = 1
    call Allocate_DT(L_Full,nShell,iShp_rs,JNUM,JSYM,nSym,Memory=LFULL)

    ! (pw|xy): (wa|xy) of this vector symmetry, and the memory per vector of Laq and Lxy
    mAct = 0
    if (iPW > 0) then
      call Allocate_DT(Scr,Ext(iPW)%nA,nBas,JSYM,nSym,1)
      do l=1,nSym
        k = Mul(l,JSYM)
        mAct = mAct+Ext(iPW)%nA(k)*nBas(l)
        if (k <= l) mAct = mAct+nnA(k,l)
      end do
    end if

    ! Ext_IntJK2: Laq, Lat and Lxy per vector, Jrs per reduced-set element (JSYM = 1)
    mJK = 0
    mJKrs = 0
    do iX=1,nJK
      do l=1,nSym
        k = Mul(l,JSYM)
        mJK = mJK+2*Ext(iJK(iX))%nA(k)*nBas(l)
        if (k == l) then
          mJK = mJK+nTri_Elem(Ext(iJK(iX))%nA(k))
        else if (k < l) then
          mJK = mJK+Ext(iJK(iX))%nA(k)*Ext(iJK(iX))%nA(l)
        end if
      end do
      if (JSYM == 1) then
        mJKrs = mJKrs+JKA(iX)%nPrT
        mJK = mJK+maxval(JKA(iX)%nPr(1:nSym)) ! Ld
      end if
    end do

    ! ****************     MEMORY MANAGEMENT SECTION    *****************
    ! --------------------------------------------------------------
    ! compute memory needed to store at least 1 vector of JSYM
    ! half-transformed for a given MO-index k  --> La,[k]
    ! --------------------------------------------------------------
    mTvec = 0 ! mem for storing the half-transformed vec

    do l=1,nSym
      k = Mul(l,JSYM)
      Mmax = 0
      do jDen=1,nKD
        Mmax = max(Mmax,nOrb(k,jDen))
      end do
      if (Mmax > 0) mTvec = max(mTvec,nBas(l))
    end do

    mTvec = max(mTvec,1)*max(nOMax,nThr) ! LabBig: one slot per orbital or thread
    if (nKD > 0) mTvec = mTvec+2*MxBasSh*nOMax*nThr ! ThrR: LK_Thr_Size words per thread

    ! ------------------------------------------------------------------
    ! ------------------------------------------------------------------

    JRED1 = InfVec(1,2,jSym)            ! red set of the 1st vec
    JRED2 = InfVec(NumCho(jSym),2,jSym) ! red set of the last vec
    myJRED2 = JRED2 ! last red set present on this node
#   ifdef _MOLCAS_MPP_
    myJRED1 = JRED1 ! first red set present on this node
    ntv0 = 0
#   endif

    ! entire red sets range for parallel run
    call GAIGOP_SCAL(JRED1,'min')
    call GAIGOP_SCAL(JRED2,'max')

    kscreen = 1
    DoScreen = .true.

    do JRED=JRED1,JRED2

      call Cho_X_nVecRS(JRED,JSYM,iVrs,nVrs)

      if (nVrs /= 0) then ! otherwise no vectors in that (jred,jsym)

        if (nVrs < 0) then
          write(u6,*) SECNAM//': Cho_X_nVecRS returned nVrs<0. STOP!'
          write(u6,*) 'nVrs=',nVrs
          call Abend()
        end if

        call Cho_X_SetRed(irc,iLoc,JRED)
        ! set index arrays at iLoc
        if (irc /= 0) then
          write(u6,*) SECNAM//'cho_X_setred non-zero return code.   rc= ',irc
          call Abend()
        end if

        IREDC = JRED

        nRS = nDimRS(JSYM,JRED)

        if (JSYM == 1) then

          call mma_allocate(Drs,nRS,max(nJD,1),Label='Drs')
          call mma_allocate(Frs,nRS,max(nJD,1),Label='Frs')
          Drs(:,:) = Zero
          Frs(:,:) = Zero

        end if

        call mma_maxDBLE(LWORK)

        ! fixed per reduced set: the map of LK_Map_Build (LK_Map_nInt_per_RS integers per element)
        ! and the J accumulators of the Ext_IntJK2 extras; per vector: Lrs, L_Full, the exchange
        ! scratch and the vectors of the extras
        nVec = min((LWORK-LFULL(2)-nRS*(LK_Map_nInt_per_RS+mJKrs))/(nRS+mTvec+LFULL(1)+mAct+mJK),min(nVrs,MaxVecPerBatch))

        if (nVec < 1) then
          write(u6,*) SECNAM//': Insufficient memory for batch'
          write(u6,*) ' LWORK= ',LWORK
          write(u6,*) ' jsym= ',jsym
          write(u6,*) ' min. mem. need= ',nRS+mTvec+LFULL(1)
          write(u6,*) ' nRS = ',nRS
          write(u6,*) ' mTvec = ',mTvec
          write(u6,*) ' LFULL = ',LFULL
          call Quit(_RC_MEMORY_ERROR_)
          nBatch = -9999 ! dummy assignment
        end if

        LREAD = nRS*nVec

        call mma_allocate(Lrs,nRS,nVec,Label='Lrs')
        if (JSYM == 1) then
          do iX=1,nJK
            call JK2_RS_Begin(JKA(iX),nRS,nVec)
          end do
        end if

        if (JSYM == 1) then
          ! Transform the J densities to reduced storage
          do i=1,nJD
            call LK_Full2RS(Dens(iJD(i))%DAO,Drs(:,i),jSym,iLoc)
          end do
        end if

        ! BATCH over the vectors ----------------------------

        nBatch = (nVrs-1)/nVec+1

        do iBatch=1,nBatch

          if (iBatch == nBatch) then
            JNUM = nVrs-nVec*(nBatch-1)
          else
            JNUM = nVec
          end if

          JVEC = nVec*(iBatch-1)+iVrs
          IVEC2 = JVEC-1+JNUM

          call CWTIME(TCR1,TWR1)

          call CHO_VECRD(Lrs,LREAD,JVEC,IVEC2,JSYM,NUMV,IREDC,MUSED)

          if ((NUMV <= 0) .or. (NUMV /= JNUM)) then
            rc = Fock_ErrIO
            return
          end if

          call CWTIME(TCR2,TWR2)
          tread(1) = tread(1)+(TCR2-TCR1)
          tread(2) = tread(2)+(TWR2-TWR1)

          if ((JSYM == 1) .and. (nJD > 0)) then
            ! ************ COULOMB CONTRIBUTION OF EACH J DENSITY  ****************
            !
            ! Contraction with the density matrix
            ! -----------------------------------
            ! V{#J} <- V{#J}  +  sum_rs  L(rs,{#J}) * P(rs)
            !==========================================================

            call CWTIME(TCC1,TWC1)

            call mma_allocate(VJ,JNUM,Label='VJ')

            do i=1,nJD

              call DGEMV_('T',nRS,JNUM,ONE,Lrs,nRS,Drs(:,i),1,ZERO,VJ,1)

              ! FI(rs){#J} <- FI(rs){#J} + FactCI * sum_J L(rs,{#J})*V{#J}
              !===========================================================

              Fact = real(min(jVec-iVrs,1),kind=wp)

              call DGEMV_('N',nRS,JNUM,FactCI,Lrs,nRS,VJ,1,Fact,Frs(:,i),1)

            end do

            call mma_deallocate(VJ)

            call CWTIME(TCC2,TWC2)
            tcoul(1) = tcoul(1)+(TCC2-TCC1)
            tcoul(2) = tcoul(2)+(TWC2-TWC1)

          end if  ! Coulomb contribution

          ! *************** EXCHANGE CONTRIBUTIONS  ***********************

          call CWTIME(TCS1,TWS1)
          ! -----------------------------------------------------------------
          ! Estimate the diagonals :   D(a,b) = sum_J (Lab,J)^2

          if (Estimate) then

            DIAG(iiBstR(jSym,1)+1:iiBstR(jSym,1)+NNBSTR(jSym,1)) = Zero

            do krs=1,nRS

              mrs = iiBstR(JSYM,iLoc)+krs
              jrs = IndRed(mrs,iLoc) ! address in 1st red set

              do jvc=1,JNUM

                Diag(jrs) = Diag(jrs)+Lrs(krs,jvc)**2

              end do

            end do

          end if

          call CWTIME(TCS2,TWS2)
          tscrn(1) = tscrn(1)+(TCS2-TCS1)
          tscrn(2) = tscrn(2)+(TWS2-TWS1)

          !                                                              *
          !***************************************************************
          !***************************************************************
          !***************************************************************
          !                                                              *
          ! L_Full and Lab are kept over the batches of this reduced set and only reallocated
          ! when JNUM changes (a fresh allocation of L_Full per batch costs page faults)
          call CWTIME(TCA1,TWA1)
          if (JNUM /= JNUM_Alloc) then
            if (JNUM_Alloc > 0) then
              call mma_deallocate(LabBig)
              call mma_deallocate(ThrR)
              call LK_Map_Free(Map)
              call Deallocate_DT(L_Full)
            end if
            call Allocate_DT(L_Full,nShell,iShp_rs,JNUM,JSYM,nSym)
            call LK_Map_Build(Map,L_Full,jSym,iLoc,IREDC,iShp_rs,nnShl)
            ! the exchange scratch only if there is an exchange density (counted in mTvec only then;
            ! an extras-only call, e.g. Ext_IntJK2, needs none)
            if (nKD > 0) then
              call mma_allocate(LabBig,MaxB*JNUM*max(nOMax,nThr),Label='LabBig')
              call mma_allocate(ThrR,[1,LK_Thr_Size(MxBasSh,JNUM,nOMax)],[0,nThr-1],Label='ThrR')
            else
              call mma_allocate(LabBig,1,Label='LabBig')
              call mma_allocate(ThrR,[1,1],[0,nThr-1],Label='ThrR')
            end if
            JNUM_Alloc = JNUM
          end if
          call CWTIME(TCA2,TWA2)
          talloc(1) = talloc(1)+(TCA2-TCA1)
          talloc(2) = talloc(2)+(TWA2-TWA1)

          call CWTIME(TCX1,TWX1)

          ! Reorder vectors to Full-dimensions
          !
          ! Vectors are returned in the storage LaJ,b with the restriction:
          !
          !    Sym(a) >= Sym(b)
          !
          ! and blocked in shell pairs

          ! same as CHO_getShFull(Lrs,lread,JNUM,JSYM,IREDC,L_Full,SvShp,nnShl,iShp_rs,nnShl_tot),
          ! with the target addresses precomputed in LK_Map_Build
          call LK_GetShFull(Map,Lrs,JNUM,L_Full,SvShp,nThr)

          call CWTIME(TCX2,TWX2)
          texch(1) = texch(1)+(TCX2-TCX1)
          texch(2) = texch(2)+(TWX2-TWX1)
          tgsf(1) = tgsf(1)+(TCX2-TCX1)
          tgsf(2) = tgsf(2)+(TWX2-TWX1)

          if (DoScreen) then

            call CWTIME(TCS1,TWS1)

            ! Compute DH(a,b)=sqrt(D(a,b)) from the updated diagonals.
            !                              Only the symmetry blocks with
            !                              compound symmetry JSYM are computed
            ! ----------------------------------------------------------------
            ired1 = 1 ! location of the 1st red set
            call swap_tosqrt(irc,ired1,NNBSTRT(1),JSYM,DIAH,DIAG)
            if (irc /= 0) then
              write(u6,*) SECNAM//': swap_tosqrt non-zero return code. rc= ',irc
              call Abend()
            end if

            call CWTIME(TCS2,TWS2)
            tscrn(1) = tscrn(1)+(TCS2-TCS1)
            tscrn(2) = tscrn(2)+(TWS2-TWS1)

          end if

          call CWTIME(TCO1,TWO1)

          ! state of the LK kernels for this batch: pointers to the arrays of this routine
          call LK_Work_Init(LKW,JSYM,iLoc,JNUM,MxBasSh,MaxRedT,Opt%LKExactBound,L_Full,LabBig,LabP,AbsC,CutV,Faa,FaaB,Fia,MLk, &
                            MLs,SumAClk,SvShp,tThr,Ylk,Indx,iOffLab,iShp_rs,kOffSh,nnBfShp,InL,KeepL,ThrI,ThrR)

          do jDen=1,nKD

            do kSym=1,nSym

              lSym = Mul(JSYM,kSym)

              if (nOrb(kSym,jDen) < 1) cycle

              ! exchange of this density and symmetry block (module Cho_LK_Kernels)
              call LK_Work_Block(LKW,kSym,lSym,kOff(kSym,jDen),nOrb(kSym,jDen),tau(jDen),xtau(jDen),thrv(jDen),fXK(jDen), &
                                 Dens(iKD(jDen))%X%SB(kSym)%A2,KLT(jDen)%SB(lSym)%A1,DiaH%SB(lSym,kSym)%A2)
              call LK_Work_Check(LKW,Dens(iKD(jDen))%X%SB(kSym)%A2,KLT(jDen)%SB(lSym)%A1,DiaH%SB(lSym,kSym)%A2)
              call LK_Exch_Block(LKW,nKSym(lSym),nThr,DoScreen,KBuf)

            end do ! loop over MOs symmetry

          end do ! loop over densities

          call CWTIME(TCO2,TWO2)
          torb(1) = torb(1)+(TCO2-TCO1)
          torb(2) = torb(2)+(TWO2-TWO1)

          !                                                              *
          !***************************************************************
          !***************************************************************
          !***************************************************************
          !                                                              *
          DoScreen = .false. ! avoid redo screening inside batch loop

          ! Diagonals updating. It only makes sense if Opt%nScreen > 0

          if (Update .and. (Opt%nScreen > 0)) then

            call CWTIME(TCS1,TWS1)
            ! -----------------------------------------------------------------
            ! update the diagonals :   D(a,b) = D(a,b) - sum_J (Lab,J)^2
            !
            ! subtraction is done in the 1st reduced set
#           ifdef _MOLCAS_MPP_
            if ((nProcs > 1) .and. Is_Real_Par()) then

              do krs=1,nRS

                mrs = iiBstR(JSYM,iLoc)+krs
                jrs = IndRed(mrs,iLoc)-iiBstR(JSYM,1)

                do jvc=1,JNUM

                  DiagJ(jrs) = DiagJ(jrs)+Lrs(krs,jvc)**2
                end do

              end do

            else
#           endif

              do krs=1,nRS

                mrs = iiBstR(JSYM,iLoc)+krs
                jrs = IndRed(mrs,iLoc) ! address in 1st red set

                do jvc=1,JNUM

                  Diag(jrs) = Diag(jrs)-Lrs(krs,jvc)**2
                end do

              end do

#           ifdef _MOLCAS_MPP_
            end if
#           endif

            call CWTIME(TCS2,TWS2)
            tscrn(1) = tscrn(1)+(TCS2-TCS1)
            tscrn(2) = tscrn(2)+(TWS2-TWS1)

          end if

          if (iPW > 0) then
            ! ------------------------------------------------------------------
            ! (pw|xy) extra: Lvb,J = sum_a C(v,a) Lab,J (from L_Full), Lvw,J = sum_b Lvb,J C(w,b)
            ! (lower triangle for sym(v) = sym(w)), (wa|xy) += sum_J L(wa,J) L(xy,J), and at the
            ! last batch of the last reduced set the transformation to (pw|xy) in Ext%Res
            ! ------------------------------------------------------------------
            call CWTIME(TCI1,TWI1)
            iSwap = 5
            call Allocate_DT(Lxy,Ext(iPW)%nA,Ext(iPW)%nA,JNUM,JSYM,nSym,iSwap)
            iSwap = 0
            call Allocate_DT(Laq,Ext(iPW)%nA,nBas,JNUM,JSYM,nSym,iSwap)
            call LK_Act_Vecs(Ext(iPW)%A,Ext(iPW)%nA,L_Full,Laq,Lxy,JSYM,iLoc,JNUM,iShp_rs,kOffSh,nThr)
            call PWXY_Acc(Scr,Laq,Lxy,JSYM,nSym,JNUM)
            DoTraInt = (JRED == myJRED2) .and. (iBatch == nBatch)
            if (DoTraInt) call PWXY_Tra(Scr,Ext(iPW)%Res,Ext(iPW)%P,iP0,Ext(iPW)%nP,Ext(iPW)%nA,nBas,nSym,JSYM)
            call Deallocate_DT(Lxy)
            call Deallocate_DT(Laq)
            call CWTIME(TCI2,TWI2)
            tintg(1) = tintg(1)+(TCI2-TCI1)
            tintg(2) = tintg(2)+(TWI2-TWI1)
          end if

          do iX=1,nJK
            ! ------------------------------------------------------------------
            ! Ext_IntJK2: the vectors of A from LK_Act_Vecs (the same source as (pw|xy)),
            ! J^tu(rs) += L(rs,J) L(tu,J) (JSYM = 1), K^tu(a,b) += L(a u,J) L(b t,J) (module Cho_JK2)
            ! ------------------------------------------------------------------
            call CWTIME(TCI1,TWI1)
            i = iJK(iX)
            iSwap = 5
            call Allocate_DT(Lxy,Ext(i)%nA,Ext(i)%nA,JNUM,JSYM,nSym,iSwap)
            iSwap = 0
            call Allocate_DT(Laq,Ext(i)%nA,nBas,JNUM,JSYM,nSym,iSwap)
            iSwap = 1
            call Allocate_DT(Lat,Ext(i)%nA,nBas,JNUM,JSYM,nSym,iSwap)
            call LK_Act_Vecs(Ext(i)%A,Ext(i)%nA,L_Full,Laq,Lxy,JSYM,iLoc,JNUM,iShp_rs,kOffSh,nThr,Lat)
            if (JSYM == 1) call JK2_AccJ(JKA(iX),Lrs,Lxy,JNUM)
            call JK2_AccK(JKA(iX),Lat,JSYM,JNUM)
            call Deallocate_DT(Lat)
            call Deallocate_DT(Laq)
            call Deallocate_DT(Lxy)
            call CWTIME(TCI2,TWI2)
            tjk(1) = tjk(1)+(TCI2-TCI1)
            tjk(2) = tjk(2)+(TWI2-TWI1)
          end do

        end do ! end batch loop

        if (JNUM_Alloc > 0) then
          call mma_deallocate(LabBig)
          call mma_deallocate(ThrR)
          call LK_Map_Free(Map)
          call Deallocate_DT(L_Full)
          JNUM_Alloc = 0
        end if

        if (JSYM == 1) then
          ! J^tu of this reduced set into the AO accumulators of the Ext_IntJK2 extras
          do iX=1,nJK
            call JK2_RS_End(JKA(iX),iLoc)
          end do
          ! backtransform the Coulomb matrices to full storage, into each output with its factor
          do i=1,nJD
            do m=1,nOut
              if (cJ(m,iJD(i)) /= Zero) call LK_RS2Full_Add(F(m),Frs(:,i),cJ(m,iJD(i)),jSym,iLoc)
            end do
          end do
        end if

        ! free memory
        call mma_deallocate(Lrs)

        if (JSYM == 1) then
          call mma_deallocate(Frs)
          call mma_deallocate(Drs)
        end if

      end if

      ! Screening control section
      DoScreen = kscreen == Opt%nScreen

      if (.not. DoScreen) then
        kscreen = kscreen+1
      else
        kscreen = 1
      end if

#     ifdef _MOLCAS_MPP_
      if ((nProcs > 1) .and. Update .and. DoScreen .and. Is_Real_Par()) then
        n1 = nnBSTR(JSYM,1)
        call GADgop(DiagJ,n1,'+')
        Diag(iiBstR(JSYM,1)+1:iiBstR(JSYM,1)+n1) = Diag(iiBstR(JSYM,1)+1:iiBstR(JSYM,1)+n1)-DiagJ(1:n1)
        DiagJ(1:n1) = Zero
      end if
      ! Need to activate the screening to setup the contributing shell
      ! indices the first time the loop is entered .OR. whenever other nodes
      ! have performed screening in the meanwhile
      if ((nProcs > 1) .and. (.not. DoScreen) .and. (nVrs == 0) .and. Is_Real_Par()) then
        ntv0 = ntv0+1
        DoScreen = (JRED < myJRED1) .or. (ntv0 >= Opt%nScreen)
        if (DoScreen) ntv0 = 0
      end if
#     endif

    end do ! loop over red sets

    if (iPW > 0) call Deallocate_DT(Scr)

  end do ! loop over JSYM

  ! Ext_IntJK2: MO transformation into Res; each process has added its own vectors into its
  ! (zeroed) accumulators, so Res is summed over the processes once here
  call CWTIME(TCI1,TWI1)
  do iX=1,nJK
    i = iJK(iX)
    call JK2_Tra(JKA(iX),Ext(i)%P,Ext(i)%iP0,Ext(i)%nP,Ext(i)%Res)
    if (size(Ext(i)%Res) > 0) call GADGOp(Ext(i)%Res,size(Ext(i)%Res),'+')
    call JK2_Free(JKA(iX))
  end do
  call mma_deallocate(JKA)
  call mma_deallocate(iJK)
  call CWTIME(TCI2,TWI2)
  tjk(1) = tjk(1)+(TCI2-TCI1)
  tjk(2) = tjk(2)+(TWI2-TWI1)

  ! Fold the exchange of each K density (shell-pair blocked) into the outputs (TRI)
  do jDen=1,nKD
    do m=1,nOut
      fK = KFold(m,jDen)
      if (fK == Zero) cycle

      do iSym=1,nSym

        do iaSh=1,nShell

          ioffa = kOffSh(iaSh,iSym)

          ! ibSh < iaSh
          ! -----------
          do ibSh=1,iaSh-1

            iShp = nTri_Elem(iaSh-1)+ibSh

            iOffAB = nnBfShp(iShp,iSym)

            ioffb = kOffSh(ibSh,iSym)

            do ib=1,nBasSh(iSym,ibSh)

              do ia=1,nBasSh(iSym,iaSh)

                iab = nBasSh(iSym,iaSh)*(ib-1)+ia

                iag = ioffa+ia
                ibg = ioffb+ib

                iabg = iTri(iag,ibg)

                F(m)%SB(iSym)%A1(iabg) = F(m)%SB(iSym)%A1(iabg)+fK*KLT(jDen)%SB(iSym)%A1(iOffAB+iab)

              end do

            end do

          end do

          ! ibSh = iaSh
          ! -----------
          iShp = nTri_Elem(iaSh)

          iOffAB = nnBfShp(iShp,iSym)

          do ib=1,nBasSh(iSym,iaSh)

            do ia=ib,nBasSh(iSym,iaSh)

              iab = nTri_Elem(ia-1)+ib

              iag = ioffa+ia
              ibg = ioffa+ib

              iabg = nTri_Elem(iag-1)+ibg

              F(m)%SB(iSym)%A1(iabg) = F(m)%SB(iSym)%A1(iabg)+fK*KLT(jDen)%SB(iSym)%A1(iOffAB+iab)

            end do

          end do

        end do

      end do

    end do
  end do

  call Deallocate_DT(KLT)
  call mma_deallocate(thrv)
  call mma_deallocate(xtau)
  call mma_deallocate(tau)
  call mma_deallocate(kOff)
  call mma_deallocate(nOrb)
  call mma_deallocate(KFold)
  call mma_deallocate(fXK)
  call mma_deallocate(iJD)
  call mma_deallocate(iKD)
  call mma_deallocate(Fia)
  call mma_deallocate(Faa)
  if (nThr > 1) call mma_deallocate(KBuf)
  tscrn(:) = tscrn(:)+sum(tThr(:,1,:),dim=2)
  tmotr(:) = tmotr(:)+sum(tThr(:,2,:),dim=2)
  texch(:) = texch(:)+sum(tThr(:,3,:),dim=2)
  call mma_deallocate(tThr)
  call mma_deallocate(LabP)
  call mma_deallocate(ThrI)
  call mma_deallocate(CutV)
  call mma_deallocate(KeepL)
  call mma_deallocate(InL)
  call mma_deallocate(MLs)
  call mma_deallocate(FaaB)
  call mma_deallocate(iOffLab)
  call mma_deallocate(SvShp)
  call mma_deallocate(iShp_rs)
  call mma_deallocate(nnBfShp)
  call mma_deallocate(kOffSh)
  call mma_deallocate(Indx)
  call mma_deallocate(SumAClk)
  call mma_deallocate(MLk)
  call mma_deallocate(Ylk)
  call mma_deallocate(AbsC)
  call Deallocate_DT(DiaH)
# ifdef _MOLCAS_MPP_
  if ((nProcs > 1) .and. Update .and. Is_Real_Par()) call mma_deallocate(DiagJ)
# endif
  call mma_deallocate(Diag)

  call CWTIME(TOTCPU2,TOTWALL2)
  TOTCPU = TOTCPU2-TOTCPU1
  TOTWALL = TOTWALL2-TOTWALL1

  ! Write out timing information
  if (timings .or. Opt%Timing) then

    CFmt = '(2x,A)'
    write(u6,*)
    write(u6,CFmt) 'Cholesky LK timing from '//SECNAM
    write(u6,CFmt) '------------------------------------'
    write(u6,*)
    write(u6,CFmt) '- - - - - - - - - - - - - - - - - - - - - - - - -'
    write(u6,CFmt) 'Fock matrix construction        CPU       WALL'
    write(u6,CFmt) '- - - - - - - - - - - - - - - - - - - - - - - - -'

    write(u6,'(2x,A26,2f10.2)') 'READ VECTORS                              ',tread(1),tread(2)
    write(u6,'(2x,A26,2f10.2)') 'COULOMB                                   ',tcoul(1),tcoul(2)
    write(u6,'(2x,A26,2f10.2)') 'SCREENING OVERHEAD                        ',tscrn(1),tscrn(2)
    write(u6,'(2x,A26,2f10.2)') 'MO HALF-TRANSFORM VECTORS                 ',tmotr(1),tmotr(2)
    write(u6,'(2x,A26,2f10.2)') 'EXCHANGE                                  ',texch(1),texch(2)
    write(u6,'(2x,A26,2f10.2)') '  of which CHO_getShFull                  ',tgsf(1),tgsf(2)
    write(u6,'(2x,A26,2f10.2)') 'LOOP OVER ORBITALS (elapsed)              ',torb(1),torb(2)
    write(u6,'(2x,A26,2f10.2)') 'ALLOCATE L_FULL, LAB                      ',talloc(1),talloc(2)
    write(u6,'(2x,A,I4)') 'Threads in loop over orbitals: ',nThr
    if (iPW > 0) write(u6,'(2x,A26,2f10.2)') '(PW|XY) INTEGRALS                         ',tintg(1),tintg(2)
    if (nJK > 0) write(u6,'(2x,A26,2f10.2)') '(PQ|TU), (PT|QU) INTEGRALS                ',tjk(1),tjk(2)
    write(u6,*)
    write(u6,'(2x,A26,2f10.2)') 'TOTAL                                     ',TOTCPU,TOTWALL
    write(u6,CFmt) '- - - - - - - - - - - - - - - - - - - - - - - - -'
    write(u6,*)

  end if

  ! Print the Fock-matrix
# ifdef _DEBUGPRINT_
  if (Debug) then ! to avoid double printing in SCF-debug

    write(u6,'(6X,A)') 'TEST PRINT FROM '//SECNAM
    write(u6,'(6X,A)')
    write(u6,'(6X,A)') '***** FOCK MATRIX AO-BASIS *****'
    do m=1,nOut
      write(u6,'(6X,A,I3)') '******** OUTPUT ',m
      do ISYM=1,NSYM
        if (NBAS(ISYM) > 0) then
          write(u6,'(6X,A)')
          write(u6,'(6X,A,I2)') 'SYMMETRY SPECIES: ',ISYM
          call TRIPRT('','',F(m)%SB(iSym)%A1,NBAS(ISYM))
        end if
      end do
    end do

  end if
# endif

  rc = Fock_OK

end subroutine Fock_Build_LK

!***********************************************************************
subroutine LK_Full2RS(XLT,Xab,jSym,iLoc)
! Gather of the totally symmetric matrix XLT (TRI storage) into the reduced set at iLoc:
! Xab(jRab) = XLT(ab) for the element jRab = (a,b) of the reduced set (as swap_full2rs).
!   XLT (in)  matrix in TRI storage; Xab (out) size nnBstR(jSym,iLoc); jSym = 1, iLoc (in)

  use Cholesky, only: iBas, iiBstR, IndRed, iRS2F, nnBstR
  use Index_Functions, only: iTri
  use Data_Structures, only: DSBA_Type
  use Definitions, only: wp, iwp

  type(DSBA_Type), intent(in) :: XLT
  real(kind=wp), intent(out) :: Xab(:)
  integer(kind=iwp), intent(in) :: jSym, iLoc
  integer(kind=iwp) :: iab, iag, ias, ibg, ibs, iRab, iSyma, jRab, kRab
  integer(kind=iwp), external :: cho_isao

  do jRab=1,nnBstR(jSym,iLoc)
    kRab = iiBstr(jSym,iLoc)+jRab
    iRab = IndRed(kRab,iLoc)
    iag = iRS2F(1,iRab) ! global address
    ibg = iRS2F(2,iRab)
    iSyma = cho_isao(iag) ! symmetry block; Sym(b) = Sym(a)
    ias = iag-iBas(iSyma) ! address within that symmetry block
    ibs = ibg-iBas(iSyma)
    iab = iTri(ias,ibs)
    Xab(jRab) = XLT%SB(iSyma)%A1(iab)
  end do

end subroutine LK_Full2RS

!***********************************************************************
subroutine LK_RS2Full_Add(XLT,Xab,Fact,jSym,iLoc)
! Scatter-add of the reduced-set vector Xab (reduced set at iLoc) into the totally symmetric
! matrix XLT (TRI storage): XLT(ab) = XLT(ab) + Fact*Xab(jRab) (as swap_rs2full with add).
!   XLT (inout) matrix in TRI storage; Xab (in) size nnBstR(jSym,iLoc); Fact, jSym = 1, iLoc (in)

  use Cholesky, only: iBas, iiBstR, IndRed, iRS2F, nnBstR
  use Index_Functions, only: iTri
  use Data_Structures, only: DSBA_Type
  use Definitions, only: wp, iwp

  type(DSBA_Type), intent(inout) :: XLT
  real(kind=wp), intent(in) :: Xab(:), Fact
  integer(kind=iwp), intent(in) :: jSym, iLoc
  integer(kind=iwp) :: iab, iag, ias, ibg, ibs, iRab, iSyma, jRab, kRab
  integer(kind=iwp), external :: cho_isao

  do jRab=1,nnBstR(jSym,iLoc)
    kRab = iiBstr(jSym,iLoc)+jRab
    iRab = IndRed(kRab,iLoc)
    iag = iRS2F(1,iRab) ! global address
    ibg = iRS2F(2,iRab)
    iSyma = cho_isao(iag) ! symmetry block; Sym(b) = Sym(a)
    ias = iag-iBas(iSyma) ! address within that symmetry block
    ibs = ibg-iBas(iSyma)
    iab = iTri(ias,ibs)
    XLT%SB(iSyma)%A1(iab) = XLT%SB(iSyma)%A1(iab)+Fact*Xab(jRab)
  end do

end subroutine LK_RS2Full_Add

end module Fock_Build_LK_Mod
