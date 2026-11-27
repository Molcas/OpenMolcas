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

subroutine CHO_LK_CASSCF(DLT,FLT,MSQ,W_PWXY,FactXI,nFIorb,nAorb,nChM,Ash,DoActive,nScreen,dmpk,dFmat,CMO,ExFac)
!*********************************************************************
!  Author : F. Aquilante
!
!           This routine makes use of the "Local K" scheme for
!                computing the exchange terms in both the Inactive
!                and Active Fock matrix
!
! *************** INACTIVE AO-BASIS FOCK MATRIX **********************
!
!   FI(ab) = 2 * sum_J  Lab,J * V(J)  -  sum_Jk  Lka,J * Lkb,J
!
! ***************   ACTIVE AO-BASIS FOCK MATRIX **********************
!
!   FA(ab) = sum_J  Lab,J * U(J)  -  0.5 * sum_Jw  Lwa,J * Lwb,J
!
! ***************   (WA|XY) integrals     ****************************
!
!   (WA|XY) = sum_J  L(wa,J) * L(xy,J)
!
!*********************************************************************
!
!      V(J) = sum_gd  Lgd,J * DI(gd)     DI=DLT(1)
!      U(J) = sum_gd  Lgd,J * DA(gd)     DA=DLT(2)
!
!      a,b,g,d:  AO-index
!      k:        MO-index   belonging to (Frozen+Inactive)
!      u,w,x,y:  MO-indices belonging to (Active)
!
!*********************************************************************

use Cholesky, only: iBasSh, iiBstR, IndRed, IndRSh, InfVec, iRS2F, iShlSO, iSOShl, MaxRed, nBas, nBasSh, nDimRS, nnBstR, nnBstRsh, &
                    nnBstRT, nnShl, nnShl_tot, nShell, &
                    nSym, NumCho, NumChT, timings
use Symmetry_Info, only: Mul
use Index_Functions, only: iTri
use Fock_util_global, only: Estimate, Update
use Data_Structures, only: DSBA_Type, NDSBA_Type, SBA_Type, twxy_Type, V1
use Cholesky_Structures, only: Allocate_DT, Deallocate_DT, L_Full_Type
#ifdef _MOLCAS_MPP_
use Para_Info, only: Is_Real_Par, nProcs
#endif
#ifdef _OPENMP
use omp_lib, only: omp_get_max_threads, omp_get_thread_num
#endif
use stdalloc, only: mma_allocate, mma_deallocate, mma_maxDBLE
use Constants, only: Zero, One, Half
use, intrinsic :: iso_c_binding, only: c_intptr_t, c_loc
use Definitions, only: wp, iwp, u6

#include "intent.fh"

implicit none
integer(kind=iwp) :: JNUM_Alloc
type(DSBA_Type), intent(in) :: DLT(2), MSQ, Ash(2), CMO
type(DSBA_Type), intent(inout) :: FLT(2)
real(kind=wp), intent(_OUT_) :: W_PWXY(*)
real(kind=wp), intent(in) :: FactXI, dmpk, dFmat, ExFac
integer(kind=iwp), intent(in) :: nFIorb(8), nAorb(8), nChM(8), nScreen
logical(kind=iwp), intent(in) :: DoActive
integer(kind=iwp) :: i, ia, iab, iag, iaSh, ib, iBatch, ibg, ibSh, iCase, iE, ik, iLoc, ioffa, iOffAB, ioffb, irc, ired1, IREDC, &
                     iS, ish, iShp, iSwap, ISYM, iSyma, iSymb, iSymv, IVEC2, iVrs, jDen, jK, jK_a, JNUM, JRED, JRED1, JRED2, &
                     jrs, jSym, jvc, JVEC, k, kMOs, kOff(8,2), krs, kscreen, kSym, l, LFMAX, LFULL(2), LKsh, LKshp, LREAD, &
                     lSym, LWORK, MaxB, MaxRedT, MaxVecPerBatch, mrs, mTvec, mTvec1, mTvec2, MUSED, MxB, MxBasSh, myJRED2, &
                     n1, nAt, NAv, NAw, nBatch, nDen, nIt, nMOs, nnA(8,8), nnO, nRS, NumCV, NUMV, NumVT, nVec, nVrs
real(kind=wp) :: Fact, FactC(2), FactX(2), fcorr, LKThr, SKsh, tau(2), TCC1, TCC2, TCINT1, TCINT2, tcoul(2), TCR1, TCR2, TCS1, &
                 TCS2, TCX1, TCX2, texch(2), thrv(2), tintg(2), tmotr(2), tread(2), TOTCPU, TOTCPU1, TOTCPU2, &
                 TOTWALL, TOTWALL1, TOTWALL2, tscrn(2), TWC1, TWC2, TWINT1, TWINT2, TWR1, TWR2, TWS1, TWS2, TWX1, &
                 TWX2, xtau(2)
logical(kind=iwp) :: add, DoScreen, DoTraInt
#ifdef _DEBUGPRINT_
logical(kind=iwp) :: Debug
#endif
type(DSBA_Type) :: KLT(2)
type(SBA_Type) :: Laq(1), Lxy
type(twxy_Type) :: Scr
type(NDSBA_Type) :: DIAH
type(L_Full_Type), target :: L_Full
integer(kind=iwp) :: nRun
integer(kind=iwp), allocatable :: mPos(:,:), mRun(:), mShp(:), mStr(:,:)
logical(kind=iwp) :: ShpRuns
type(V1), allocatable :: LabP(:,:)
logical(kind=iwp) :: Batch, LKBatch
logical(kind=iwp), allocatable :: InL(:,:), KeepL(:,:)
character(len=8) :: EnvVal
integer(kind=iwp) :: iErr, iOff, iThr, nK, nKSym(8), nO, nOMax, nOrb(8,2), nThr
integer(kind=iwp), allocatable :: iOffLab(:)
real(kind=wp), allocatable, target :: LabBig(:)
real(kind=wp), allocatable :: FaaB(:,:), KBuf(:,:), MLs(:,:), tThr(:,:,:)
real(kind=wp), pointer :: CP(:,:) => null()
real(kind=wp) :: TCA1, TCA2, talloc(2), TCO1, TCO2, tgsf(2), torb(2), TWA1, TWA2, TWO1, TWO2
character(len=50) :: CFmt
integer(kind=iwp), allocatable :: Indx(:,:), iShp_rs(:), kOffSh(:,:), nnBfShp(:,:)
real(kind=wp), allocatable :: AbsC(:,:), Diag(:), Drs(:,:), Faa(:,:), Fia(:,:), Frs(:,:), Lrs(:,:), MLk(:,:), SumAClk(:,:), &
                              SvShp(:,:), &
                              VJ(:), Ylk(:,:)
#ifdef _MOLCAS_MPP_
integer(kind=iwp) :: myJRED1, NNBSTMX, ntv0
real(kind=wp), allocatable :: DiagJ(:)
#endif
logical(kind=iwp), parameter :: DoRead = .false.
character(len=*), parameter :: SECNAM = 'CHO_LK_CASSCF'
real(kind=wp), external :: Cho_LK_ScreeningThreshold, ddot_
integer(kind=iwp), external :: Cho_LK_MaxVecPerBatch

!                                                                      *
!***********************************************************************
!                                                                      *
#ifdef _DEBUGPRINT_
Debug = .false. ! to avoid double printing in CASSCF-debug
#endif

DoTraInt = .false.
IREDC = -1 ! unknown reduced set in core

FactC(:) = [one,one]
FactX(:) = [FactXI*ExFac,-Half*ExFac]

nDen = 2 ! inactive and active density, respectively

if (.not. DoActive) nDen = 1

call CWTIME(TOTCPU1,TOTWALL1) ! start clock for total time

! 1 --> CPU   2 --> Wall
tread(:) = zero ! time read/transform vectors
tcoul(:) = zero ! time for computing Coulomb
texch(:) = zero ! time for computing Exchange
tintg(:) = zero ! time for computing (tw|xy) integrals
tmotr(:) = zero ! time for the half-transf of vectors
tscrn(:) = zero ! time for screening overhead
tgsf(:) = zero  ! time in CHO_getShFull (included in exchange)
talloc(:) = zero ! time for allocating L_Full and Lab
torb(:) = zero  ! time of the (threaded) loop over orbitals

! ==================================================================
call set_nnA(nSym,nAorb,nnA)

! Various offsets
! ----------------
MaxB = nBas(1)
do ISYM=2,NSYM
  MaxB = max(MaxB,nBas(iSym))
end do

!*************************************************

nnO = 0
nIt = 0
do jDen=1,nDen

  kOff(1,jDen) = nnO

  do ISYM=2,NSYM

    nnO = nnO+nFIorb(iSym-1)*(2-jDen)+nChM(iSym-1)*(jDen-1)

    kOff(iSym,jDen) = nnO

  end do

  nnO = nnO+nFIorb(nSym)*(2-jDen)+nChM(nSym)*(jDen-1)

  nIt = nIt+nnO*(2-jDen) ! tot # of (inactive+frozen) orbitals

end do

nAt = nnO-nIt ! tot # of active orb (decomp. Active density)

! Define max number of vectors to be treated in core at once

MaxVecPerBatch = Cho_LK_MaxVecPerBatch()

! Define the basic screening threshold

LKThr = Cho_LK_ScreeningThreshold(dFmat)

! Adjust the damping according to the Abs(Max BLB)
!tbp, may 2013: adjustment moved to Cho_LK_ScreeningThreshold
fcorr = dmpK
!tbp if (dFmat > zero) then
!tbp   if (dFmat < 1.0e3_wp*LKThr) then
!tbp     fcorr = dmpk*1.0e-2_wp
!tbp   end if
!tbp   if (dFmat <= LKThr) fcorr = fcorr*1.0e-2_wp
!tbp end if

tau(1) = (LKThr/max(1,nIt))*fcorr ! Inactive fock matrix screening
tau(2) = (LKThr/max(1,nAt))*fcorr ! Active fock matrix screening

MaxRedT = MaxRed
call GAIGOP_SCAL(MaxRedT,'+')

if (Estimate) then
  do i=1,nDen
    tau(i) = tau(i)/MaxRedT
  end do
end if

xtau(1) = sqrt(tau(1))
xtau(2) = sqrt(tau(2))

! Vector MO transformation screening thresholds
NumVT = NumChT
call GAIGOP_SCAL(NumVT,'+')
thrv(1) = (sqrt(LKThr/(max(1,nIt)*NumVT)))*fcorr
thrv(2) = (sqrt(LKThr/(max(1,nAt)*NumVT)))*fcorr

call mma_allocate(DIAG,NNBSTRT(1),Label='DIAG')

#ifdef _MOLCAS_MPP_
if ((nProcs > 1) .and. Update .and. Is_Real_Par()) then
  NNBSTMX = 0
  do i=1,nSym
    NNBSTMX = max(NNBSTMX,NNBSTR(i,1))
  end do
  call mma_allocate(diagJ,NNBSTMX,Label='diagJ')
  diagJ(:) = Zero
end if
#endif
do jDen=1,nDen
  call Allocate_DT(KLT(jDen),nBas,nBas,nSym,aCase='TRI')
  KLT(jDen)%A0(:) = Zero
end do

! *************** Read the diagonal integrals (stored as 1st red set)
if (Update) call CHO_IODIAG(DIAG,2) ! 2 means "read"

! allocate memory for sqrt(D(a,b)) stored in full (squared) dim
call Allocate_DT(DIAH,nBas,nBas,nSym)
DIAH%A0(:) = Zero

! number of threads for the loop over orbitals
nThr = 1
#ifdef _OPENMP
nThr = omp_get_max_threads()
#endif

! orbitals per symmetry: inactive (MSQ, jDen=1) and active (Ash(2), jDen=2)
nOrb(:,:) = 0
nOrb(1:nSym,1) = nFIorb(1:nSym)
if (nDen == 2) nOrb(1:nSym,2) = nChM(1:nSym)
nOMax = maxval(nOrb(1:nSym,1:nDen))

! allocate memory for the abs(C(l)[k]) (one per thread)
call mma_allocate(AbsC,[1,MaxB],[0,nThr-1],Label='AbsC')

! allocate memory for the Y(l)[k] vectors
call mma_allocate(Ylk,MaxB,nnO,Label='Ylk')

! allocate memory for the ML[k] lists of largest elements in significant shells
call mma_allocate(MLk,nShell,nnO,Label='MLk')

! allocate memory for the list of  S:= sum_l abs(C(l)[k]) for each shell
call mma_allocate(SumAClk,nShell,nnO,Label='SumAClk')

! allocate memory for the Index arrays
call mma_allocate(Indx,[0,nShell],[1,nnO],Label='Indx')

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
Faa(:,:) = Zero
Fia(:,:) = Zero

! *** Determine S:= sum_l C(l)[k]^2  in each shell of C(a,k)
do jDen=1,nDen
  do kSym=1,nSym

    if (jDen == 2) then
      do jK=1,nChM(kSym)
        jK_a = jK+kOff(kSym,jDen)

        do iaSh=1,nShell

          SKsh = zero
          iS = kOffSh(iaSh,kSym)+1
          iE = kOffSh(iaSh,kSym)+nBasSh(kSym,iaSh)
          do ik=iS,iE
            SKsh = SKsh+Ash(2)%SB(kSym)%A2(ik,jK)**2
          end do

          SumAClk(iaSh,jk_a) = SKsh

        end do
      end do

    else
      do jK=1,nFIorb(kSym)
        jK_a = jK+kOff(kSym,jDen)

        do iaSh=1,nShell

          SKsh = zero
          iS = kOffSh(iaSh,kSym)+1
          iE = kOffSh(iaSh,kSym)+nBasSh(kSym,iaSh)
          do ik=iS,iE
            SKsh = SKsh+MSQ%SB(kSym)%A2(ik,jK)**2
          end do

          SumAClk(iaSh,jk_a) = SKsh

        end do
      end do

    end if

  end do
end do

! *** Compute Shell-pair Offsets in the K-matrix

do iSyma=1,nSym

  LKshp = 0

  do iaSh=1,nShell

    do ibSh=1,iaSh

      iShp = iaSh*(iaSh-1)/2+ibSh

      nnBfShp(iShp,iSyma) = LKShp

      LKShp = LKShp+nBasSh(iSyma,iaSh)*nBasSh(iSyma,ibSh)-(1-min((iaSh-ibSh),1))*nBasSh(iSyma,iaSh)*(nBasSh(iSyma,iaSh)-1)/2

    end do

  end do

  nKSym(iSyma) = LKShp

end do

! per-thread buffers for the exchange matrix and the timings
if (nThr > 1) then
  call mma_allocate(KBuf,[1,maxval(nKSym(1:nSym))],[0,nThr-1],Label='KBuf')
  KBuf(:,:) = Zero
end if
call mma_allocate(tThr,[1,2],[1,3],[0,nThr-1],Label='tThr')
tThr(:,:,:) = Zero
allocate(LabP(nShell,0:max(nOMax,nThr)))
call mma_allocate(KeepL,[1,nShell],[0,max(nOMax,nThr)],Label='KeepL')
call mma_allocate(InL,[1,nShell],[1,max(nOMax,1)],Label='InL')
call mma_allocate(MLs,[1,nShell],[1,max(nOMax,1)],Label='MLs')
call mma_allocate(FaaB,[1,nShell],[1,max(nOMax,1)],Label='FaaB')
call mma_allocate(iOffLab,nShell,Label='iOffLab')
! the batched MO transformation can be switched off with MOLCAS_LK_BATCH=0 (for testing)
LKBatch = .true.
call get_environment_variable('MOLCAS_LK_BATCH',EnvVal,status=iErr)
if (iErr == 0) LKBatch = EnvVal(1:1) /= '0'

! *** Mapping shell pairs from the full to the reduced set

call Mk_iShp_rs(iShp_rs,nShell)

! *************** BIG LOOP OVER VECTORS SYMMETRY *******************
do jSym=1,nSym

  NumCV = NumCho(jSym)
  call GAIGOP_SCAL(NumCV,'max')
  if (NumCV < 1) cycle

  JNUM = 1
  call Allocate_DT(L_Full,nShell,iShp_rs,JNUM,JSYM,nSym,Memory=LFULL)

  iCase = 1 ! (wa|xy)
  call Allocate_DT(Scr,nAorb,nBas,JSYM,nSym,iCase)

  ! ****************     MEMORY MANAGEMENT SECTION    *****************
  !---------------------------------------------------------------
  ! compute memory needed to store at least 1 vector of JSYM
  ! and do all the subsequent calculations
  !---------------------------------------------------------------
  mTvec = 0
  mTvec1 = 0
  mTvec2 = 0
  MxB = 0
  do l=1,nSym
    k = Mul(l,JSYM)
    if ((nFIorb(k)+nChM(k)) > 0) MxB = max(MxB,nBas(l))
    mTvec1 = mTvec1+nAorb(k)*nBas(l)
    if (k <= l) mTvec2 = mTvec2+nnA(k,l)
  end do
  mTvec = mTvec1+mTvec2

  LFMAX = mTvec+LFULL(1) ! L_Full is kept over the batches: no re-use of its memory for the active vec
  mTvec = max(MxB,1)*max(nOMax,nThr) ! mem for storing half-transformed vec (LabBig)

  ! ------------------------------------------------------------------
  ! ------------------------------------------------------------------

  iLoc = 3 ! use scratch location in reduced index arrays

  JRED1 = InfVec(1,2,jSym)            ! red set of the 1st vec
  JRED2 = InfVec(NumCho(jSym),2,jSym) ! red set of the last vec
# ifdef _MOLCAS_MPP_
  myJRED1 = JRED1 ! first red set present on this node
  ntv0 = 0
# endif
  myJRED2 = JRED2 ! last red set present on this node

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
        call Abend()
      end if

      call Cho_X_SetRed(irc,iLoc,JRED)
      ! set index arrays at iLoc
      if (irc /= 0) then
        write(u6,*) SECNAM//'cho_X_setred non-zero rc = ',irc
        call Abend()
      end if

      IREDC = JRED

      nRS = nDimRS(JSYM,JRED)

      if (JSYM == 1) then
        call mma_allocate(Drs,nRS,nDen,Label='Drs')
        call mma_allocate(Frs,nRS,nDen,Label='Frs')
        Drs(:,:) = Zero
        Frs(:,:) = Zero
      end if

      call mma_maxDBLE(LWORK)

      nVec = min((LWORK-LFULL(2))/(nRS+mTvec+LFMAX),min(nVrs,MaxVecPerBatch))

      if (nVec < 1) then
        write(u6,*) SECNAM//': Insufficient memory for batch'
        write(u6,*) 'LWORK= ',LWORK
        write(u6,*) 'min. mem. need= ',nRS+mTvec+LFMAX
        write(u6,*) 'jsym= ',jsym
        write(u6,*) ' nRS = ',nRS
        write(u6,*) ' mTvec = ',mTvec
        write(u6,*) ' LFMAX = ',LFMAX
        call Abend()
        nBatch = -9999 ! dummy assignment
      end if

      LREAD = nRS*nVec

      call mma_allocate(Lrs,nRS,nVec,Label='Lrs')

      if (JSYM == 1) then
        ! Transform the densities to reduced set storage
        add = .false.
        call swap_full2rs(irc,iLoc,nRS,nDen,JSYM,DLT,Drs,add)
      end if

      ! BATCH over the vectors ----------------------------

      nBatch = (nVrs-1)/nVec+1

      JNUM_Alloc = 0 ! nothing allocated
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

        if ((NUMV <= 0) .or. (NUMV /= JNUM)) return

        call CWTIME(TCR2,TWR2)
        tread(1) = tread(1)+(TCR2-TCR1)
        tread(2) = tread(2)+(TWR2-TWR1)

        if (JSYM == 1) then

          call CWTIME(TCC1,TWC1)

          call mma_allocate(VJ,JNUM,Label='VJ')

          Fact = real(min(jVec-iVrs,1),kind=wp)

          do jDen=1,nDen
            ! ************ COULOMB CONTRIBUTIONS  *********************
            !
            !  jDen=1   ---> inactive fock matrix
            !  jDen=2   ---> active fock matrix
            !
            ! Contraction with the density matrix
            ! -----------------------------------
            ! V{#J} =  sum_rs  L(rs,{#J}) * DI(rs)
            !==========================================================

            call DGEMV_('T',nRS,JNUM,ONE,Lrs,nRS,Drs(:,jDen),1,ZERO,VJ,1)

            ! F(rs){#J} <- F(rs){#J} + FactC * sum_J L(rs,{#J})*V{#J}
            !===============================================================

            call DGEMV_('N',nRS,JNUM,FactC(jDen),Lrs,nRS,VJ,1,Fact,Frs(:,jDen),1)

          end do
          call mma_deallocate(VJ)

          call CWTIME(TCC2,TWC2)
          tcoul(1) = tcoul(1)+(TCC2-TCC1)
          tcoul(2) = tcoul(2)+(TWC2-TWC1)

        end if ! Coulomb contribution

        ! *************** EXCHANGE CONTRIBUTIONS  ***********************

        call CWTIME(TCS1,TWS1)
        ! -----------------------------------------------------------------
        ! Estimate the diagonals :   D(a,b) = sum_J (Lab,J)^2

        if (Estimate) then

          Diag(iiBstR(jSym,1)+1:iiBstR(jSym,1)+NNBSTR(jSym,1)) = Zero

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
        ! L_Full and Lab are kept over the batches of a reduced set and only reallocated when
        ! JNUM changes: a fresh allocation of L_Full per batch costs page faults and zeroing.
        call CWTIME(TCA1,TWA1)
        if (JNUM /= JNUM_Alloc) then
          if (JNUM_Alloc > 0) then
            call mma_deallocate(LabBig)
            call LK_Map_Free()
            call Deallocate_DT(L_Full)
          end if
          call Allocate_DT(L_Full,nShell,iShp_rs,JNUM,JSYM,nSym)
          call LK_Map_Build()
          call mma_allocate(LabBig,MaxB*JNUM*max(nOMax,nThr),Label='LabBig')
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
        call LK_GetShFull()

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

          call CWTIME(TCS2,TWS2)
          tscrn(1) = tscrn(1)+(TCS2-TCS1)
          tscrn(2) = tscrn(2)+(TWS2-TWS1)

        end if

        call CWTIME(TCO1,TWO1)

        do jDen=1,nDen

          do kSym=1,nSym

            lSym = Mul(JSYM,kSym)

            if ((nOrb(kSym,jDen) < 1) .or. (nBas(lSym) == 0)) cycle
            if (jDen == 2) then
              CP => Ash(2)%SB(kSym)%A2
            else
              CP => MSQ%SB(kSym)%A2
            end if

            nO = nOrb(kSym,jDen)
            nK = nKSym(lSym)
            ! batched (DGEMM over orbitals) MO transformation for lSym >= kSym, unless disabled
            Batch = (lSym >= kSym) .and. LKBatch

            ! Lab slots: one per orbital (batched; per shell an n1 x nO block) or one per thread
            iOff = 0
            do iaSh=1,nShell
              n1 = nBasSh(lSym,iaSh)*JNUM
              if (Batch) then
                iOffLab(iaSh) = iOff
                do jK=1,nO
                  LabP(iaSh,jK)%A(1:n1) => LabBig(iOff+(jK-1)*n1+1:iOff+jK*n1)
                end do
                iOff = iOff+n1*nO
              else
                do iThr=0,nThr-1
                  LabP(iaSh,iThr)%A(1:n1) => LabBig(iThr*nBas(lSym)*JNUM+iOff+1:iThr*nBas(lSym)*JNUM+iOff+n1)
                end do
                iOff = iOff+n1
              end if
            end do

            ! Orbitals (and in the batched MO step, shells) are independent; each thread
            ! accumulates K in its own buffer KBuf (zero on entry, zeroed after the reduction).
            !$omp parallel default(shared) private(jK,iThr,i,iaSh,iSh) if(nThr > 1)
            iThr = 0
#           ifdef _OPENMP
            iThr = omp_get_thread_num()
#           endif
            if (DoScreen) then
              !$omp do schedule(dynamic)
              do jK=1,nO
                call LK_Screen(jK,iThr)
              end do
              !$omp end do
            end if
            if (Batch) then
              ! shell lists of the orbitals as flags InL and the shell maxima MLs
              !$omp do schedule(static)
              do jK=1,nO
                InL(:,jK) = .false.
                MLs(:,jK) = Zero
                do iSh=1,Indx(0,jK+kOff(kSym,jDen))
                  InL(Indx(iSh,jK+kOff(kSym,jDen)),jK) = .true.
                  MLs(Indx(iSh,jK+kOff(kSym,jDen)),jK) = MLk(iSh,jK+kOff(kSym,jDen))
                end do
              end do
              !$omp end do
              !$omp do schedule(dynamic)
              do iaSh=1,nShell
                call LK_MOtr_Batch(iaSh,iThr)
              end do
              !$omp end do
              ! each shell iaSh updates its own K blocks (iaSh,ibSh<=iaSh): no reduction
              !$omp do schedule(dynamic)
              do iaSh=nShell,1,-1
                call LK_Exch_Batch(iaSh,iThr)
              end do
              !$omp end do
            else
              !$omp do schedule(dynamic)
              do jK=1,nO
                call LK_MOtr(jK,iThr,iThr)
                if (nThr > 1) then
                  call LK_Exch(jK,iThr,iThr,KBuf(1:nK,iThr))
                else
                  call LK_Exch(jK,iThr,iThr,KLT(jDen)%SB(lSym)%A1)
                end if
              end do
              !$omp end do
            end if
            if ((nThr > 1) .and. (.not. Batch)) then
              !$omp do schedule(static)
              do i=1,nK
                KLT(jDen)%SB(lSym)%A1(i) = KLT(jDen)%SB(lSym)%A1(i)+sum(KBuf(i,:))
                KBuf(i,:) = Zero
              end do
              !$omp end do
            end if
            !$omp end parallel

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

        ! ************  END EXCHANGE CONTRIBUTION  ****************

        ! Diagonals updating. It only makes sense if Nscreen > 0

        if (Update .and. (Nscreen > 0)) then

          call CWTIME(TCS1,TWS1)
          ! -----------------------------------------------------------------
          ! update the diagonals :   D(a,b) = D(a,b) - sum_J (Lab,J)^2
          !
          ! subtraction is done in the 1st reduced set
#         ifdef _MOLCAS_MPP_
          if ((nProcs > 1) .and. Is_Real_Par()) then

            do krs=1,nRS

              mrs = iiBstR(JSYM,iLoc)+krs
              jrs = IndRed(mrs,iLoc)-iiBstR(JSYM,1)

              do jvc=1,JNUM

                DiagJ(jrs) = DiagJ(jrs)+Lrs(krs,jvc)**2
              end do

            end do

          else
#         endif

            do krs=1,nRS

              mrs = iiBstR(JSYM,iLoc)+krs
              jrs = IndRed(mrs,iLoc) ! address in 1st red set

              do jvc=1,JNUM

                Diag(jrs) = Diag(jrs)-Lrs(krs,jvc)**2
              end do

            end do

#         ifdef _MOLCAS_MPP_
          end if
#         endif

          call CWTIME(TCS2,TWS2)
          tscrn(1) = tscrn(1)+(TCS2-TCS1)
          tscrn(2) = tscrn(2)+(TWS2-TWS1)

        end if

        ! Lvw,J , strictly LT storage
        iSwap = 5
        call Allocate_DT(Lxy,nAorb,nAorb,JNUM,JSYM,nSym,iSwap)
        iSwap = 0 ! Lvb,J are returned
        call Allocate_DT(Laq(1),nAorb,nBas,JNUM,JSYM,nSym,iSwap)
        ! ----------------------------------------------------------------
        ! First half Active transformation  Lvb,J = sum_a  C(v,a) * Lab,J
        ! ----------------------------------------------------------------

        call CWTIME(TCINT1,TWINT1)

        ! Set up the skipping flags
        ! The memory used before for the full-dimension AO-vectors
        !     is now re-used to store half and full transformed
        !     vectors in the active space
        !----------------------------------------------------------

        kMOs = 1
        nMOs = 1 ! Active MOs (1st set)

        ! from L_Full (LK_Act_Tr), unless MOLCAS_LK_BATCH=0
        if (LKBatch) then
          call LK_Act_Tr()
        else
          call CHO_X_getVtra(irc,Lrs,LREAD,jVEC,JNUM,JSYM,iSwap,IREDC,nMOs,kMOs,Ash,Laq(1),DoRead)
        end if

        if (irc /= 0) return

        ! ----------------------------------------------------------------
        ! Active-Active transformation  Lvw,J = sum_b  Lvb,J * C(w,b)
        ! ----------------------------------------------------------------
        if (JSYM == 1) then

          do iSymb=1,nSym

            NAv = nAorb(iSymb)

            if (NAv > 0) then

              do JVC=1,JNUM

                call DGEMM_Tri('N','T',NAv,NAv,NBAS(iSymb),One,Laq(1)%SB(iSymb)%A3(:,:,JVC),NAv,Ash(1)%SB(iSymb)%A2,NAv,Zero, &
                               Lxy%SB(iSymb)%A2(:,JVC),NAv)

              end do

            end if

          end do

        else

          ! ----------------------------------------------------------------
          ! Active-Active transformation  Lvw,J = sum_b  Lvb,J * C(w,b)
          ! ----------------------------------------------------------------
          do iSymb=1,nSym

            iSymv = Mul(JSYM,iSymb)
            NAv = nAorb(iSymv)
            NAw = nAorb(iSymb) ! iSymb=iSymw

            if ((NAv*NAw /= 0) .and. (iSymv < iSymb)) then

              do JVC=1,JNUM

                call DGEMM_('N','T',NAv,NAw,NBAS(iSymb),One,Laq(1)%SB(iSymv)%A3(:,:,JVC),NAv,Ash(1)%SB(iSymb)%A2,NAw,Zero, &
                            Lxy%SB(iSymv)%A2(:,JVC),NAv)

              end do

            end if

          end do

        end if

        ! *************** EVALUATION OF THE (WA|XY) INTEGRALS ***********

        DoTraInt = (JRED == myJRED2) .and. (iBatch == nBatch)

        call CHO_eval_waxy(irc,Scr,Laq(1),Lxy,W_PWXY,nAorb,JSYM,JNUM,DoTraInt,CMO)

        call CWTIME(TCINT2,TWINT2)
        tintg(1) = tintg(1)+(TCINT2-TCINT1)
        tintg(2) = tintg(2)+(TWINT2-TWINT1)

        if (irc /= 0) return

        call Deallocate_DT(Lxy)
        call Deallocate_DT(Laq(1))

        ! --------------------------------------------------------------------
        ! --------------------------------------------------------------------

      end do ! end batch loop

      if (JNUM_Alloc > 0) then
        call mma_deallocate(LabBig)
        call LK_Map_Free()
        call Deallocate_DT(L_Full)
        JNUM_Alloc = 0
      end if

      if (JSYM == 1) then
        ! backtransform fock matrix to full storage
        add = .true.
        call swap_rs2full(irc,iLoc,nRS,nDen,JSYM,FLT,Frs,add)
      end if

      ! free memory
      call mma_deallocate(Lrs)

      if (JSYM == 1) then
        call mma_deallocate(Frs)
        call mma_deallocate(Drs)
      end if

    end if

    ! Screening control section
    DoScreen = kscreen == Nscreen

    if (.not. DoScreen) then
      kscreen = kscreen+1
    else
      kscreen = 1
    end if

#   ifdef _MOLCAS_MPP_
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
      DoScreen = ((JRED < myJRED1) .or. (ntv0 >= Nscreen))
      if (DoScreen) ntv0 = 0
    end if
#   endif

  end do ! loop over red sets

  call Deallocate_DT(Scr)

end do ! loop over JSYM

! Accumulate Coulomb and Exchange contributions
do jDen=1,nDen

  do iSym=1,nSym

    do iaSh=1,nShell

      ioffa = kOffSh(iaSh,iSym)

      ! ibSh < iaSh
      ! -----------
      do ibSh=1,iaSh-1

        iShp = iaSh*(iaSh-1)/2+ibSh

        iOffAB = nnBfShp(iShp,iSym)

        ioffb = kOffSh(ibSh,iSym)

        do ib=1,nBasSh(iSym,ibSh)

          do ia=1,nBasSh(iSym,iaSh)

            iab = nBasSh(iSym,iaSh)*(ib-1)+ia

            iag = ioffa+ia
            ibg = ioffb+ib

            FLT(jDen)%SB(iSym)%A1(iTri(iag,ibg)) = FLT(jDen)%SB(iSym)%A1(iTri(iag,ibg))+KLT(jDen)%SB(iSym)%A1(iOffAB+iab)

          end do

        end do

      end do

      ! ibSh = iaSh
      ! -----------
      iShp = iaSh*(iaSh+1)/2

      iOffAB = nnBfShp(iShp,iSym)

      do ib=1,nBasSh(iSym,iaSh)

        do ia=ib,nBasSh(iSym,iaSh)

          iab = ia*(ia-1)/2+ib

          iag = ioffa+ia
          ibg = ioffa+ib

          FLT(jDen)%SB(iSym)%A1(iTri(iag,ibg)) = FLT(jDen)%SB(iSym)%A1(iTri(iag,ibg))+KLT(jDen)%SB(iSym)%A1(iOffAB+iab)

        end do

      end do

    end do

  end do

end do

call mma_deallocate(Faa)
call mma_deallocate(Fia)
if (nThr > 1) call mma_deallocate(KBuf)
tscrn(:) = tscrn(:)+sum(tThr(:,1,:),dim=2)
tmotr(:) = tmotr(:)+sum(tThr(:,2,:),dim=2)
texch(:) = texch(:)+sum(tThr(:,3,:),dim=2)
call mma_deallocate(tThr)
deallocate(LabP)
call mma_deallocate(KeepL)
call mma_deallocate(InL)
call mma_deallocate(MLs)
call mma_deallocate(FaaB)
call mma_deallocate(iOffLab)
nullify(CP)
call mma_deallocate(SvShp)
call mma_deallocate(iShp_rs)
call mma_deallocate(nnBfShp)
call mma_deallocate(kOffSh)
call mma_deallocate(Indx)
call mma_deallocate(SumAClk)
call mma_deallocate(MLk)
call mma_deallocate(Ylk)
call mma_deallocate(AbsC)
call Deallocate_DT(DIAH)
do jDen=1,nDen
  call Deallocate_DT(KLT(jDen))
end do
#ifdef _MOLCAS_MPP_
if ((nProcs > 1) .and. Update .and. Is_Real_Par()) call mma_deallocate(DiagJ)
#endif
call mma_deallocate(Diag)

call CWTIME(TOTCPU2,TOTWALL2)
TOTCPU = TOTCPU2-TOTCPU1
TOTWALL = TOTWALL2-TOTWALL1

! Write out timing information
if (timings) then

  CFmt = '(2x,A)'
  write(u6,*)
  write(u6,CFmt) 'Cholesky RASSCF timing from '//SECNAM
  write(u6,CFmt) '----------------------------------------'
  write(u6,*)
  write(u6,CFmt) '- - - - - - - - - - - - - - - - - - - - - - - - -'
  write(u6,CFmt) 'Fock matrix construction        CPU       WALL   '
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
  write(u6,'(2x,A26,2f10.2)') '(PU|VX) INTEGRALS                         ',tintg(1),tintg(2)
  write(u6,*)
  write(u6,'(2x,A26,2f10.2)') 'TOTAL                                     ',TOTCPU,TOTWALL
  write(u6,CFmt) '- - - - - - - - - - - - - - - - - - - - - - - - -'
  write(u6,*)

end if

! Print the Fock-matrix
#ifdef _DEBUGPRINT_
if (Debug) then ! to avoid double printing in CASSCF-debug

  write(u6,'(6X,A)') 'TEST PRINT FROM '//SECNAM
  write(u6,'(6X,A)')
  write(u6,'(6X,A)') '***** INACTIVE FOCK MATRIX ***** '
  do ISYM=1,NSYM
    if (NBAS(ISYM) > 0) then
      write(u6,'(6X,A)')
      write(u6,'(6X,A,I2)') 'SYMMETRY SPECIES:',ISYM
      call TRIPRT('','',FLT(1)%SB(ISYM)%A1,NBAS(ISYM))
    end if
  end do
  if (DoActive) then
    write(u6,'(6X,A)')
    write(u6,'(6X,A)') '***** ACTIVE FOCK MATRIX ***** '
    do ISYM=1,NSYM
      if (NBAS(ISYM) > 0) then
        write(u6,'(6X,A)')
        write(u6,'(6X,A,I2)') 'SYMMETRY SPECIES:',ISYM
        call TRIPRT('','',FLT(2)%SB(ISYM)%A1,NBAS(ISYM))
      end if
    end do
  end if

end if
#endif

return

contains

subroutine LK_Map_Build()
! Positions in L_Full%A0 (for vector 1, and the stride per vector) of every element of the current
! reduced set, as used by CHO_getShFull; valid as long as L_Full (reduced set, JNUM) is unchanged.

  integer(kind=iwp) :: i1, iag, ias, iaSg, iaSh, ibg, ibs, ibSg, ibSh, iRab, iRun, iShp, iSyma, iSymb, jRab, kRab, nR
  integer(kind=iwp), allocatable :: nSeen(:)
  integer(kind=c_intptr_t) :: iBase
  integer(kind=iwp), external :: cho_isao

  nR = nnBstR(jSym,iLoc)
  if (nR /= nDimRS(jSym,IREDC)) then
    write(u6,*) SECNAM//': inconsistent reduced set dimensions ',nR,nDimRS(jSym,IREDC)
    call Abend()
  end if
  call mma_allocate(mPos,2,max(nR,1),Label='mPos')
  call mma_allocate(mStr,2,max(nR,1),Label='mStr')
  call mma_allocate(mShp,max(nR,1),Label='mShp')
  iBase = transfer(c_loc(L_Full%A0(1)),iBase)

  do jRab=1,nR
    kRab = iiBstr(jSym,iLoc)+jRab
    iRab = IndRed(kRab,iLoc) ! addr in 1st red set
    iShp = IndRSh(iRab) ! shell pair to which it belongs
    iag = iRS2F(1,iRab) ! global address
    ibg = iRS2F(2,iRab)
    iaSh = iSOShl(iag) ! shell to which it belongs
    ibSh = iSOShl(ibg)
    iaSg = iShlSO(iag) ! index of SO within its shell
    ibSg = iShlSO(ibg)
    iSyma = cho_isao(iag) ! symmetry block
    iSymb = Mul(jSym,iSyma) ! iSyma >= iSymb
    ias = iaSg-iBasSh(iSyma,iaSh) ! addr within its shell
    ibs = ibSg-iBasSh(iSymb,ibSh)
    mShp(jRab) = iShp_rs(iShp)
    if (JSYM == 1) then
      ! L(a,J,b) and L(b,J,a)
      call SetPos(1,jRab,L_Full%SPB(iSyma,iShp_rs(iShp),1)%A3,ias,ibs,iBase)
      i1 = 1
      if (ibSh /= iaSh) i1 = 2
      call SetPos(2,jRab,L_Full%SPB(iSyma,iShp_rs(iShp),i1)%A3,ibs,ias,iBase)
    else
      i1 = 1
      if (iaSh < ibSh) i1 = 2
      call SetPos(1,jRab,L_Full%SPB(iSyma,iShp_rs(iShp),i1)%A3,ias,ibs,iBase)
      mPos(2,jRab) = 0
      mStr(2,jRab) = 0
    end if
  end do

  ! Runs of consecutive elements of the same shell pair (the reduced sets are ordered by shell
  ! pairs). LK_GetShFull works run by run if every shell pair is a single run.
  nRun = 0
  do jRab=1,nR
    if (jRab == 1) then
      nRun = 1
    else if (mShp(jRab) /= mShp(jRab-1)) then
      nRun = nRun+1
    end if
  end do
  call mma_allocate(mRun,nRun+1,Label='mRun')
  call mma_allocate(nSeen,nnShl,Label='nSeen')
  nSeen(:) = 0
  iRun = 0
  do jRab=1,nR
    if (jRab > 1) then
      if (mShp(jRab) == mShp(jRab-1)) cycle
    end if
    iRun = iRun+1
    mRun(iRun) = jRab
    nSeen(mShp(jRab)) = nSeen(mShp(jRab))+1
  end do
  mRun(nRun+1) = nR+1
  ShpRuns = all(nSeen(:) <= 1)
  call mma_deallocate(nSeen)

end subroutine LK_Map_Build

subroutine SetPos(k,jRab,A3,i,j,iBase)
! map entry k of element jRab: position of A3(i,1,j) in L_Full%A0 and stride per vector
  integer(kind=iwp), intent(in) :: k, jRab, i, j
  real(kind=wp), pointer, intent(in) :: A3(:,:,:)
  integer(kind=c_intptr_t), intent(in) :: iBase
  integer(kind=c_intptr_t) :: iAddr
  iAddr = transfer(c_loc(A3(i,1,j)),iAddr)
  mPos(k,jRab) = int((iAddr-iBase)/(storage_size(L_Full%A0)/8),kind=iwp)+1
  mStr(k,jRab) = size(A3,1)
end subroutine SetPos

subroutine LK_Map_Free()
  call mma_deallocate(mPos)
  call mma_deallocate(mStr)
  call mma_deallocate(mShp)
  call mma_deallocate(mRun)
end subroutine LK_Map_Free

subroutine LK_GetShFull()
! Lrs(rs,J) --> L_Full (full shell-pair blocked storage) and SvShp(:,1) = max over the vectors
! of the shell-pair norms, using the map from LK_Map_Build. The elements of L_Full not in the
! reduced set are zero from the allocation and never written.

  integer(kind=iwp) :: iRun, jRab, JVEC, nR
  real(kind=wp) :: s, sMax, v
  real(kind=wp), allocatable :: SvM(:), SvT(:)

  nR = nnBstR(jSym,iLoc)
  SvShp(:,:) = Zero
  if (ShpRuns) then
    ! one shell pair at a time, all vectors: the writes stay within the (small) blocks of this
    ! shell pair in L_Full, and the shell pairs are independent (no reduction needed)
    !$omp parallel do default(shared) private(iRun,jRab,JVEC,s,sMax,v) schedule(dynamic,16) if(nThr > 1)
    do iRun=1,nRun
      sMax = Zero
      do JVEC=1,JNUM
        s = Zero
        if (JSYM == 1) then
          do jRab=mRun(iRun),mRun(iRun+1)-1
            v = Lrs(jRab,JVEC)
            L_Full%A0(mPos(1,jRab)+mStr(1,jRab)*(JVEC-1)) = v
            L_Full%A0(mPos(2,jRab)+mStr(2,jRab)*(JVEC-1)) = v
            s = s+v**2
          end do
        else
          do jRab=mRun(iRun),mRun(iRun+1)-1
            v = Lrs(jRab,JVEC)
            L_Full%A0(mPos(1,jRab)+mStr(1,jRab)*(JVEC-1)) = v
            s = s+v**2
          end do
        end if
        sMax = max(sMax,s)
      end do
      SvShp(mShp(mRun(iRun)),1) = sMax
    end do
    !$omp end parallel do
    return
  end if
  !$omp parallel default(shared) private(jRab,JVEC,v,SvM,SvT) if(nThr > 1)
  allocate(SvM(nnShl),SvT(nnShl))
  SvM(:) = Zero
  !$omp do schedule(static)
  do JVEC=1,JNUM
    SvT(:) = Zero
    if (JSYM == 1) then
      do jRab=1,nR
        v = Lrs(jRab,JVEC)
        L_Full%A0(mPos(1,jRab)+mStr(1,jRab)*(JVEC-1)) = v
        L_Full%A0(mPos(2,jRab)+mStr(2,jRab)*(JVEC-1)) = v
        SvT(mShp(jRab)) = SvT(mShp(jRab))+v**2
      end do
    else
      do jRab=1,nR
        v = Lrs(jRab,JVEC)
        L_Full%A0(mPos(1,jRab)+mStr(1,jRab)*(JVEC-1)) = v
        SvT(mShp(jRab)) = SvT(mShp(jRab))+v**2
      end do
    end if
    SvM(:) = max(SvM(:),SvT(:))
  end do
  !$omp end do
  !$omp critical (LK_GetShFull_SvShp)
  SvShp(:,1) = max(SvShp(:,1),SvM(:))
  !$omp end critical (LK_GetShFull_SvShp)
  deallocate(SvM,SvT)
  !$omp end parallel

end subroutine LK_GetShFull

subroutine LK_Act_Tr()
! First half active transformation Laq(1): L(v,b,J) = sum_a Ash(1)(v,a) L(a,b,J).
! Same result as CHO_X_getVtra (iSwap=0), but read from L_Full (built by LK_GetShFull) with one
! DGEMM per shell pair, instead of a second scatter of the reduced-set vectors. L_Full holds only
! blocks with Sym(first index) >= Sym(second index), so b is the first index if Sym(b) >= Sym(a),
! else a. Threaded over the shells of b (distinct output columns).

  integer(kind=iwp) :: i1, ib, iShp, iSymA, iSymB, jv, kaSh, kbSh, kOa, kOb, na, nb, nv
  real(kind=wp), allocatable :: CT(:,:), W(:,:,:)

  do iSymB=1,nSym ! symmetry of b (AO index kept)
    iSymA = Mul(iSymB,JSYM) ! symmetry of a (AO index contracted) and of v
    nv = nAorb(iSymA)
    if (nv*nBas(iSymA)*nBas(iSymB) == 0) cycle
    call mma_allocate(CT,nBas(iSymA),nv,Label='CT')
    CT(:,:) = transpose(Ash(1)%SB(iSymA)%A2(1:nv,1:nBas(iSymA)))

    !$omp parallel do schedule(dynamic) default(shared) private(i1,ib,iShp,jv,kaSh,kbSh,kOa,kOb,na,nb,W) if(nThr > 1)
    do kbSh=1,nShell
      nb = nBasSh(iSymB,kbSh)
      if (nb == 0) cycle
      kOb = kOffSh(kbSh,iSymB)
      if (iSymB >= iSymA) then
        allocate(W(nb,JNUM,nv))
      else
        allocate(W(nv,JNUM,nb))
      end if
      W(:,:,:) = Zero
      do kaSh=1,nShell
        na = nBasSh(iSymA,kaSh)
        iShp = iTri(kaSh,kbSh)
        if (iShp_rs(iShp) <= 0) cycle
        if (na*nnBstRSh(JSym,iShp_rs(iShp),iLoc) <= 0) cycle
        kOa = kOffSh(kaSh,iSymA)
        if (iSymB >= iSymA) then
          ! W(bJ,v) += sum_a L(bJ,a) * CT(a,v)
          i1 = 1
          if (kbSh < kaSh) i1 = 2
          call DGEMM_('N','N',nb*JNUM,nv,na,One,L_Full%SPB(iSymB,iShp_rs(iShp),i1)%A21,nb*JNUM,CT(kOa+1,1),nBas(iSymA),One,W, &
                      nb*JNUM)
        else
          ! W(v,Jb) += sum_a CT(a,v) * L(a,Jb)
          i1 = 1
          if (kaSh < kbSh) i1 = 2
          call DGEMM_('T','N',nv,JNUM*nb,na,One,CT(kOa+1,1),nBas(iSymA),L_Full%SPB(iSymA,iShp_rs(iShp),i1)%A12,na,One,W,nv)
        end if
      end do
      if (iSymB >= iSymA) then
        do jv=1,JNUM
          do ib=1,nb
            Laq(1)%SB(iSymA)%A3(1:nv,kOb+ib,jv) = W(ib,jv,1:nv)
          end do
        end do
      else
        do jv=1,JNUM
          do ib=1,nb
            Laq(1)%SB(iSymA)%A3(1:nv,kOb+ib,jv) = W(1:nv,jv,ib)
          end do
        end do
      end if
      deallocate(W)
    end do
    !$omp end parallel do

    call mma_deallocate(CT)
  end do

end subroutine LK_Act_Tr

subroutine LK_Screen(jK,iThr)
! LK screening setup for orbital jK (symmetry kSym, density jDen): Ylk, MLk and the sorted
! list Indx of significant shells. Thread-safe for distinct jK.

  integer(kind=iwp), intent(in) :: jK, iThr
  integer(kind=iwp) :: ibs, ik, iml, ish, iTmp, jK_a, jml, jmlmax, n1, n2, numSh
  real(kind=wp) :: TCS1, TCS2, TWS1, TWS2, xTmp, YMax, YshMax
  character :: Mode

  jK_a = jK+kOff(kSym,jDen)


    call CWTIME(TCS1,TWS1)
    !--------------------------------------------------------------
    ! Setup the screening
    !--------------------------------------------------------------
    do ik=1,nBas(kSym)
      AbsC(ik,iThr) = abs(CP(ik,jK))
    end do

    if (lSym >= kSym) then
      !-----------------------------------------------------------
      ! Y(l)[k] = sum_n  DH(l,n) * |C(n)[k]|
      !===========================================================
      Mode = 'N'
      n1 = nBas(lSym)
      n2 = nBas(kSym)

    else
      !-----------------------------------------------------------
      ! Y(l)[k] = sum_n  DH(n,l) * |C(n)[k]|
      !===========================================================
      Mode = 'T'
      n1 = nBas(kSym)
      n2 = nBas(lSym)

    end if

    if (n1 > 0) call DGEMV_(Mode,n1,n2,ONE,DiaH%SB(lSym,kSym)%A2,n1,AbsC(:,iThr),1,ZERO,Ylk(1,jK_a),1)

    ! List the shells present in Y(l)[k] by the largest element
    do ish=1,nShell
      YshMax = zero
      do ibs=1,nBasSh(lSym,ish)
        YshMax = max(YshMax,Ylk(koffSh(ish,lSym)+ibs,jK_a))
      end do
      MLk(ish,jK_a) = YshMax
    end do

    ! Sort the list ML[k]
    numSh = 0 ! # of significant shells
    jml = 1

    do ish=1,nShell
      Indx(ish,jK_a) = ish
    end do

    do while (jml <= nShell)

      YMax = MLk(jml,jK_a)
      jmlmax = jml

      do iml=jml+1,nShell ! get the max
        if (MLk(iml,jK_a) > YMax) then
          YMax = MLk(iml,jK_a)
          jmlmax = iml
        end if
      end do

      if (jmlmax /= jml) then ! swap positions
        xTmp = MLk(jml,jK_a)
        iTmp = Indx(jml,jK_a)
        MLk(jml,jK_a) = YMax
        Indx(jml,jK_a) = Indx(jmlmax,jK_a)
        MLk(jmlmax,jK_a) = xTmp
        Indx(jmlmax,jK_a) = iTmp
      end if

      ! Exact bounds (quadratic scaling of the MO transformation)
      !if (MLk(jml,jK_a)*MLk(1,jK_a) >= tau(jDen)) then
      ! Here we use a non-exact bound for the exchange matrix to achieve
      ! linear scaling. The positive definiteness of the exchange matrix
      ! combined with the structure of the density matrix makes this
      ! bound acceptable and likely to be almost exact for what concerns
      ! the exchange energy
      if (MLk(jml,jK_a) >= xtau(jDen)) then
        numSh = numSh+1
      else
        jml = nShell  ! exit the loop
      end if

      jml = jml+1

    end do

    Indx(0,jk_a) = numSh

    call CWTIME(TCS2,TWS2)
    tThr(1,1,iThr) = tThr(1,1,iThr)+(TCS2-TCS1)
    tThr(2,1,iThr) = tThr(2,1,iThr)+(TWS2-TWS1)
    !------------------------------------------------------------------

end subroutine LK_Screen

subroutine LK_MOtr(jK,iThr,iSl)
! Half-transformed vectors La,J[k] of orbital jK, one DGEMV per shell pair, stored in Lab slot
! iSl (any layout of LabP). Thread-safe for distinct iSl.

  integer(kind=iwp), intent(in) :: jK, iThr, iSl
  integer(kind=iwp) :: i1, iaSh, ibcount, ibSh, iOffShb, iSh, iShp, jK_a, n1, n2
  real(kind=wp) :: TCT1, TCT2, TWT1, TWT2
  character :: Mode

  jK_a = jK+kOff(kSym,jDen)

  do iSh=1,nShell
    if (associated(LabP(iSh,iSl)%A)) LabP(iSh,iSl)%A(:) = Zero
  end do

  ! Transform vectors for shells in the list ML[k]
  !
  ! Screening based on the Frobenius norm: sqrt(sum_ij  A(i,j)^2)
  !
  !   || La,J[k] ||  <=  || Lab,J || * || Cb[k] ||

  call CWTIME(TCT1,TWT1)

  do iSh=1,Indx(0,jk_a)

    iaSh = Indx(iSh,jK_a)

    KeepL(iaSh,iSl) = .true.

    ibcount = 0

    do ibSh=1,nShell

      iOffShb = kOffSh(ibSh,kSym)

      iShp = iTri(iaSh,ibSh)

      if (iShp_rs(iShp) <= 0) cycle

      if ((nnBstRSh(JSym,iShp_rs(iShp),iLoc)*nBasSh(lSym,iaSh)*nBasSh(kSym,ibSh) > 0) .and. &
          (sqrt(abs(SumAClk(ibSh,jK_a)*SvShp(iShp_rs(iShp),1))) >= thrv(jDen))) then

        ibcount = ibcount+1

        if (lSym >= kSym) then

          i1 = 1
          if (iaSh < ibSh) i1 = 2

          ! LaJ,[k] = sum_b  L(aJ,b) * C(b)[k]
          ! ----------------------------------
          Mode = 'N'
          n1 = nBasSh(lSym,iaSh)*JNUM
          n2 = nBasSh(kSym,ibSh)

          call DGEMV_(Mode,n1,n2,ONE,L_Full%SPB(lSym,iShp_rs(iShp),i1)%A21,n1,CP(iOffShb+1:,jK),1, &
                      ONE,LabP(iaSh,iSl)%A,1)

        else ! lSym < kSym

          i1 = 1
          if (ibSh < iaSh) i1 = 2

          ! LJa,[k] = sum_b  L(b,Ja) * C(b)[k]
          ! ----------------------------------
          Mode = 'T'
          n1 = nBasSh(kSym,ibSh)
          n2 = JNUM*nBasSh(lSym,iaSh)

          call DGEMV_(Mode,n1,n2,ONE,L_Full%SPB(kSym,iShp_rs(iShp),i1)%A12,n1,CP(iOffShb+1:,jK),1, &
                      ONE,LabP(iaSh,iSl)%A,1)

        end if

      end if

    end do

    ! The following re-assignement is used later on to check if the
    ! iaSh vector LaJ[k] can be neglected because identically zero

    if (ibcount == 0) KeepL(iaSh,iSl) = .false.

  end do

  call CWTIME(TCT2,TWT2)
  tThr(1,2,iThr) = tThr(1,2,iThr)+(TCT2-TCT1)
  tThr(2,2,iThr) = tThr(2,2,iThr)+(TWT2-TWT1)

end subroutine LK_MOtr

subroutine LK_MOtr_Batch(iaSh,iThr)
! Half-transformed vectors La,J[k] of shell iaSh for all orbitals k at once (lSym >= kSym):
! one DGEMM per shell pair (iaSh,ibSh) over the orbitals that pass the same screening as in
! LK_MOtr. Result in LabP(iaSh,k) (columns of one n1 x nOrb block). Thread-safe for distinct iaSh.

  integer(kind=iwp), intent(in) :: iaSh, iThr
  integer(kind=iwp) :: i1, ibSh, iOffShb, iShp, j, jK, jK_a, k, n1, na, nb, nO, nS
  real(kind=wp) :: TCT1, TCT2, TWT1, TWT2
  integer(kind=iwp), allocatable :: kS(:)
  real(kind=wp), allocatable :: Cg(:,:), Tg(:,:)

  call CWTIME(TCT1,TWT1)

  nO = nOrb(kSym,jDen)
  n1 = nBasSh(lSym,iaSh)*JNUM
  KeepL(iaSh,1:nO) = .false.
  if (n1 == 0) return
  LabBig(iOffLab(iaSh)+1:iOffLab(iaSh)+n1*nO) = Zero
  if (.not. any(InL(iaSh,1:nO))) return

  allocate(kS(nO),Cg(MxBasSh,nO),Tg(n1,nO))

  do ibSh=1,nShell

    iShp = iTri(iaSh,ibSh)
    if (iShp_rs(iShp) <= 0) cycle
    nb = nBasSh(kSym,ibSh)
    if (nnBstRSh(JSym,iShp_rs(iShp),iLoc)*nb <= 0) cycle

    ! orbitals for which this shell pair contributes (same test as LK_MOtr)
    nS = 0
    do jK=1,nO
      if (.not. InL(iaSh,jK)) cycle
      jK_a = jK+kOff(kSym,jDen)
      if (sqrt(abs(SumAClk(ibSh,jK_a)*SvShp(iShp_rs(iShp),1))) >= thrv(jDen)) then
        nS = nS+1
        kS(nS) = jK
      end if
    end do
    if (nS == 0) cycle

    iOffShb = kOffSh(ibSh,kSym)
    i1 = 1
    if (iaSh < ibSh) i1 = 2

    ! LaJ,[k] = sum_b  L(aJ,b) * C(b)[k]
    if (nS == nO) then
      call DGEMM_('N','N',n1,nO,nb,ONE,L_Full%SPB(lSym,iShp_rs(iShp),i1)%A21,n1, &
                  CP(iOffShb+1:iOffShb+nb,1:nO),nb,ONE,LabBig(iOffLab(iaSh)+1),n1)
    else
      do j=1,nS
        Cg(1:nb,j) = CP(iOffShb+1:iOffShb+nb,kS(j))
      end do
      call DGEMM_('N','N',n1,nS,nb,ONE,L_Full%SPB(lSym,iShp_rs(iShp),i1)%A21,n1,Cg,MxBasSh,ZERO,Tg,n1)
      do j=1,nS
        k = iOffLab(iaSh)+(kS(j)-1)*n1
        LabBig(k+1:k+n1) = LabBig(k+1:k+n1)+Tg(:,j)
      end do
    end if
    do j=1,nS
      KeepL(iaSh,kS(j)) = .true.
    end do

  end do

  deallocate(kS,Cg,Tg)

  ! Faa,[k] = max_a sum_J  (LaJ[k])**2  (for the exchange screening)
  na = nBasSh(lSym,iaSh)
  do jK=1,nO
    FaaB(iaSh,jK) = Zero
    if (.not. KeepL(iaSh,jK)) cycle
    k = iOffLab(iaSh)+(jK-1)*n1
    do j=1,na
      FaaB(iaSh,jK) = max(FaaB(iaSh,jK),sum(LabBig(k+j:k+n1:na)**2))
    end do
  end do

  call CWTIME(TCT2,TWT2)
  tThr(1,2,iThr) = tThr(1,2,iThr)+(TCT2-TCT1)
  tThr(2,2,iThr) = tThr(2,2,iThr)+(TWT2-TWT1)

end subroutine LK_MOtr_Batch

subroutine LK_Exch_Batch(iaSh,iThr)
! Exchange contributions K(a,b) for the shell pairs (iaSh,ibSh<=iaSh), summed over all orbitals
! k that pass the same screening as in LK_Exch, as one DGEMM with inner dimension JNUM*nk:
!   F(a,b) = F(a,b) + FactX * sum_kJ  L(a,J)[k] * L(b,J)[k]
! Thread-safe for distinct iaSh (writes only the K blocks of row iaSh).

  integer(kind=iwp), intent(in) :: iaSh, iThr
  integer(kind=iwp) :: ibSh, iOffAB, iShp, j, jK, kA, kB, na, nb, nO, nS
  real(kind=wp) :: TCX1, TCX2, TWX1, TWX2, xFab
  integer(kind=iwp), allocatable :: kS(:)
  real(kind=wp), allocatable :: Ag(:), Bg(:)

  nO = nOrb(kSym,jDen)
  na = nBasSh(lSym,iaSh)
  if (na == 0) return
  if (.not. any(KeepL(iaSh,1:nO))) return

  call CWTIME(TCX1,TWX1)

  allocate(kS(nO),Ag(na*JNUM*nO),Bg(MxBasSh*JNUM*nO))

  do ibSh=1,iaSh

    nb = nBasSh(lSym,ibSh)
    if (nb == 0) cycle

    nS = 0
    do jK=1,nO
      if (.not. (InL(iaSh,jK) .and. InL(ibSh,jK))) cycle
      if (.not. (KeepL(iaSh,jK) .and. KeepL(ibSh,jK))) cycle
      if (MLs(iaSh,jK)*MLs(ibSh,jK) < tau(jDen)) cycle
      xFab = sqrt(abs(FaaB(iaSh,jK)*FaaB(ibSh,jK)))
      if (xFab < tau(jDen)/MaxRedT) cycle
      nS = nS+1
      kS(nS) = jK
    end do
    if (nS == 0) cycle

    iShp = iTri(iaSh,ibSh)
    iOffAB = nnBfShp(iShp,lSym)

    if (nS == nO) then
      kA = iOffLab(iaSh)+1
      kB = iOffLab(ibSh)+1
      if (iaSh == ibSh) then
        call DGEMM_Tri('N','T',na,na,JNUM*nO,FactX(jDen),LabBig(kA),na,LabBig(kA),na,ONE,KLT(jDen)%SB(lSym)%A1(iOffAB+1:),na)
      else
        call DGEMM_('N','T',na,nb,JNUM*nO,FactX(jDen),LabBig(kA),na,LabBig(kB),nb,ONE,KLT(jDen)%SB(lSym)%A1(iOffAB+1:),na)
      end if
    else
      do j=1,nS
        kA = iOffLab(iaSh)+(kS(j)-1)*na*JNUM
        Ag((j-1)*na*JNUM+1:j*na*JNUM) = LabBig(kA+1:kA+na*JNUM)
      end do
      if (iaSh == ibSh) then
        call DGEMM_Tri('N','T',na,na,JNUM*nS,FactX(jDen),Ag,na,Ag,na,ONE,KLT(jDen)%SB(lSym)%A1(iOffAB+1:),na)
      else
        do j=1,nS
          kB = iOffLab(ibSh)+(kS(j)-1)*nb*JNUM
          Bg((j-1)*nb*JNUM+1:j*nb*JNUM) = LabBig(kB+1:kB+nb*JNUM)
        end do
        call DGEMM_('N','T',na,nb,JNUM*nS,FactX(jDen),Ag,na,Bg,nb,ONE,KLT(jDen)%SB(lSym)%A1(iOffAB+1:),na)
      end if
    end if

  end do

  deallocate(kS,Ag,Bg)

  call CWTIME(TCX2,TWX2)
  tThr(1,3,iThr) = tThr(1,3,iThr)+(TCX2-TCX1)
  tThr(2,3,iThr) = tThr(2,3,iThr)+(TWX2-TWX1)

end subroutine LK_Exch_Batch

subroutine LK_Exch(jK,iThr,iSl,KAcc)
! Exchange contribution of orbital jK from its half-transformed vectors in Lab slot iSl;
! K is accumulated in KAcc. Thread-safe for distinct (iThr,iSl).

  integer(kind=iwp), intent(in) :: jK, iThr, iSl
  real(kind=wp), intent(inout) :: KAcc(:)
  integer(kind=iwp) :: ia, iaSh, iaSkip, ibSh, ibSkip, Inc, iOffAB, iOffShb, iSh, iShp, jK_a, lSh, mSh, n1, n2, nBs
  real(kind=wp) :: TCS1, TCS2, TCX1, TCX2, Tmp, TWS1, TWS2, TWX1, TWX2, xFab
  character :: Mode, Mode2

  jK_a = jK+kOff(kSym,jDen)

  ! Prepare the J-screening

  call CWTIME(TCS1,TWS1)

  do iSh=1,Indx(0,jk_a)

    iaSh = Indx(iSh,jK_a)

    if (.not. KeepL(iaSh,iSl)) cycle

    if (lSym >= kSym) then

      ! Faa,[k] = sum_J  (LaJ[k])**2
      ! ------------------------------
      Inc = nBasSh(lSym,iaSh)
      n1 = 1

    else ! lSym < kSym

      ! Faa,[k] = sum_J  (LJa[k])**2
      ! -----------------------------
      Inc = 1
      n1 = JNUM

    end if

    Tmp = Zero
    do ia=1,nBasSh(lSym,iaSh)
      Fia(ia,iThr) = DDot_(JNUM,LabP(iaSh,iSl)%A(1+n1*(ia-1):),Inc,LabP(iaSh,iSl)%A(1+n1*(ia-1):),Inc)
      Tmp = max(abs(Fia(ia,iThr)),Tmp)
    end do

    Faa(iaSh,iThr) = Tmp

  end do

  call CWTIME(TCS2,TWS2)
  tThr(1,1,iThr) = tThr(1,1,iThr)+(TCS2-TCS1)
  tThr(2,1,iThr) = tThr(2,1,iThr)+(TWS2-TWS1)

  !--------------------------------------------------------
  ! Compute exchange matrix for the interacting shell pairs
  !--------------------------------------------------------

  call CWTIME(TCX1,TWX1)

  do lSh=1,Indx(0,jK_a)

    iaSh = Indx(lSh,jK_a)

    iaSkip = merge(1,0,KeepL(iaSh,iSl))

    mSh = 1

    do while (mSh <= Indx(0,jK_a))

      ibSh = Indx(mSh,jK_a)

      ibSkip = merge(1,0,KeepL(ibSh,iSl))

      iShp = iTri(iaSh,ibSh)

      iOffShb = kOffSh(ibSh,lSym)

      iOffAB = nnBfShp(iShp,lSym)

      xFab = sqrt(abs(Faa(iaSh,iThr)*Faa(ibSh,iThr)))

      if (MLk(lSh,jK_a)*MLk(mSh,jK_a) < tau(jDen)) then

        mSh = Indx(0,jK_a)  ! skip the rest

      else if ((iaSh == ibSh) .and. (xFab >= tau(jDen)/MaxRedT) .and. (iaSkip == 1)) then

        if (lSym >= kSym) then

          ! F(a,b)[k] = F(a,b)[k] + FactX * sum_J  L(a,J)[k] * L(b,J)[k]
          ! --------------------------------------------------------------
          Mode = 'N'
          Mode2 = 'T'
          n1 = nBasSh(lSym,iaSh)
          nBs = nBasSh(lSym,iaSh)

        else ! lSym < kSym

          ! F(a,b)[k] = F(a,b)[k] + FactX * sum_J  L(J,a)[k] * L(J,b)[k]
          ! --------------------------------------------------------------
          Mode = 'T'
          Mode2 = 'N'
          n1 = JNUM
          nBs = nBasSh(lSym,iaSh)

        end if

        call DGEMM_Tri(Mode,Mode2,nBasSh(lSym,iaSh),nBasSh(lSym,ibSh),JNUM,FactX(jDen),LabP(iaSh,iSl)%A,n1, &
                       LabP(ibSh,iSl)%A,n1,ONE,KAcc(iOffAB+1:),nBs)

      else if ((iaSh > ibSh) .and. (xFab >= tau(jDen)/MaxRedT) .and. (iaSkip*ibSkip == 1)) then

        if (lSym >= kSym) then

          ! F(a,b)[k] = F(a,b)[k] + FactX * sum_J  L(a,J)[k] * L(b,J)[k]
          ! --------------------------------------------------------------
          Mode = 'N'
          Mode2 = 'T'
          nBs = nBasSh(lSym,iaSh)
          n1 = nBasSh(lSym,iaSh)
          n2 = nBasSh(lSym,ibSh)

        else ! lSym < kSym

          ! F(a,b)[k] = F(a,b)[k] + FactX * sum_J  L(J,a)[k] * L(J,b)[k]
          ! --------------------------------------------------------------
          Mode = 'T'
          Mode2 = 'N'
          n1 = JNUM
          n2 = JNUM
          nBs = nBasSh(lSym,iaSh)

        end if

        call DGEMM_(Mode,Mode2,nBasSh(lSym,iaSh),nBasSh(lSym,ibSh),JNUM,FactX(jDen),LabP(iaSh,iSl)%A,n1, &
                    LabP(ibSh,iSl)%A,n2,ONE,KAcc(iOffAB+1:),nBs)

      end if

      mSh = mSh+1 ! update shell counter

    end do

  end do

  call CWTIME(TCX2,TWX2)
  tThr(1,3,iThr) = tThr(1,3,iThr)+(TCX2-TCX1)
  tThr(2,3,iThr) = tThr(2,3,iThr)+(TWX2-TWX1)

end subroutine LK_Exch

end subroutine CHO_LK_CASSCF
