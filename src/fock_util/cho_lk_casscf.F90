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
use Cho_LK_Map, only: LK_GetShFull, LK_Map_Build, LK_Map_Free, LK_Map_Type
use Cho_LK_Kernels, only: LK_Exch, LK_Exch_Batch, LK_MOtr, LK_MOtr_Batch, LK_Screen, LK_Work_Type
use Cholesky_Structures, only: Allocate_DT, Deallocate_DT, L_Full_Type
#ifdef _MOLCAS_MPP_
use Para_Info, only: Is_Real_Par, nProcs
#endif
#ifdef _OPENMP
use omp_lib, only: omp_get_max_threads, omp_get_thread_num
#endif
use stdalloc, only: mma_allocate, mma_deallocate, mma_maxDBLE
use Constants, only: Zero, One, Half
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
                     jrs, jSym, jvc, JVEC, k, kOff(8,2), krs, kscreen, kSym, l, LFMAX, LFULL(2), LKsh, LKshp, LREAD, &
                     lSym, LWORK, MaxB, MaxRedT, MaxVecPerBatch, mrs, mTvec, mTvec1, mTvec2, MUSED, MxB, MxBasSh, myJRED2, &
                     n1, nAt, NAv, NAw, nBatch, nDen, nIt, nnA(8,8), nnO, nRS, NumCV, NUMV, NumVT, nVec, nVrs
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
type(LK_Map_Type) :: Map ! map of the current reduced set into L_Full (module Cho_LK_Map)
type(LK_Work_Type) :: LKW ! state passed to the LK kernels (module Cho_LK_Kernels)
! arrays the LK kernels access through the pointers in LKW
target :: AbsC, Faa, FaaB, Fia, iOffLab, Indx, InL, iShp_rs, KeepL, kOffSh, LabP, MLk, MLs, nnBfShp, SumAClk, SvShp, tThr, Ylk
type(V1), allocatable :: LabP(:,:)
logical(kind=iwp) :: Batch
logical(kind=iwp), allocatable :: InL(:,:), KeepL(:,:)
integer(kind=iwp) :: iOff, iThr, nK, nKSym(8), nO, nOMax, nOrb(8,2), nThr
integer(kind=iwp), allocatable :: iOffLab(:)
real(kind=wp), allocatable, target :: LabBig(:)
real(kind=wp), allocatable :: FaaB(:,:), KBuf(:,:), MLs(:,:), tThr(:,:,:)
real(kind=wp), contiguous, pointer :: CP(:,:) => null()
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
            call LK_Map_Free(Map)
            call Deallocate_DT(L_Full)
          end if
          call Allocate_DT(L_Full,nShell,iShp_rs,JNUM,JSYM,nSym)
          call LK_Map_Build(Map,L_Full,jSym,iLoc,IREDC,iShp_rs,nnShl)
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
            ! batched (DGEMM over orbitals) MO transformation for lSym >= kSym (else the per-orbital loop below)
            Batch = (lSym >= kSym)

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

            ! state of the LK kernels for this density and symmetry block (pointers to the arrays here)
            LKW%kSym = kSym
            LKW%lSym = lSym
            LKW%jSym = JSYM
            LKW%iLoc = iLoc
            LKW%JNUM = JNUM
            LKW%kOffK = kOff(kSym,jDen)
            LKW%nO = nO
            LKW%MxBasSh = MxBasSh
            LKW%MaxRedT = MaxRedT
            LKW%tau = tau(jDen)
            LKW%xtau = xtau(jDen)
            LKW%thrv = thrv(jDen)
            LKW%fX = FactX(jDen)
            LKW%ExactBound = .false.
            LKW%C => CP
            LKW%K => KLT(jDen)%SB(lSym)%A1
            LKW%DiaH => DiaH%SB(lSym,kSym)%A2
            LKW%LabBig => LabBig
            LKW%LabP => LabP
            LKW%L_Full => L_Full
            LKW%AbsC => AbsC
            LKW%Faa => Faa
            LKW%FaaB => FaaB
            LKW%Fia => Fia
            LKW%MLk => MLk
            LKW%MLs => MLs
            LKW%SumAClk => SumAClk
            LKW%SvShp => SvShp
            LKW%tThr => tThr
            LKW%Ylk => Ylk
            LKW%Indx => Indx
            LKW%iOffLab => iOffLab
            LKW%iShp_rs => iShp_rs
            LKW%kOffSh => kOffSh
            LKW%nnBfShp => nnBfShp
            LKW%InL => InL
            LKW%KeepL => KeepL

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
                call LK_Screen(LKW,jK,iThr)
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
                call LK_MOtr_Batch(LKW,iaSh,iThr)
              end do
              !$omp end do
              ! each shell iaSh updates its own K blocks (iaSh,ibSh<=iaSh): no reduction
              !$omp do schedule(dynamic)
              do iaSh=nShell,1,-1
                call LK_Exch_Batch(LKW,iaSh,iThr)
              end do
              !$omp end do
            else
              !$omp do schedule(dynamic)
              do jK=1,nO
                call LK_MOtr(LKW,jK,iThr,iThr)
                if (nThr > 1) then
                  call LK_Exch(LKW,jK,iThr,iThr,KBuf(1:nK,iThr))
                else
                  call LK_Exch(LKW,jK,iThr,iThr,KLT(jDen)%SB(lSym)%A1)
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

        ! Lvb,J from L_Full (LK_Act_Tr), as CHO_X_getVtra (iSwap=0) would return them
        call LK_Act_Tr()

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
        call LK_Map_Free(Map)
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

end subroutine CHO_LK_CASSCF
