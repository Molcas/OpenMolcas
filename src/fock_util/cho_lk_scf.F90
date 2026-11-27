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

subroutine CHO_LK_SCF(rc,nDen,FLT,KLT,nForb,nIorb,Porb,PLT,FactXI,nScreen,dmpk,dFmat)
!*********************************************************************
!  Author : F. Aquilante
!
! *************** INACTIVE AO-BASIS FOCK MATRIX **********************
!
!   F(ab) = sum_J  Lab,J * V(J)  -  sum_Jk  Lka,J * Lkb,J
!
!   Exchange term computed using the Local-exchange (LK) algorithm
!
!*********************************************************************
!
!      V(J) = sum_gd  Lgd,J * Ptot(gd)
!
!      a,b,g,d:  AO-index
!      k:        MO-index   belonging to (Frozen+Inactive)
!
!*********************************************************************

use Cholesky, only: iBasSh, iiBstR, IndRed, IndRSh, InfVec, iRS2F, iShlSO, iSOShl, MaxRed, nBas, nBasSh, nDimRS, nnBstR, nnBstRSh, &
                    nnBstRT, nnShl, nnShl_tot, nShell, nSym, NumCho, NumChT, timings
use Symmetry_Info, only: Mul
use Index_Functions, only: iTri
use Fock_util_global, only: Estimate, Update
use Data_Structures, only: DSBA_Type, NDSBA_Type, V1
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
use Constants, only: Zero, One
use Definitions, only: wp, iwp, u6

implicit none
integer(kind=iwp), intent(out) :: rc
integer(kind=iwp), intent(in) :: nDen, nForb(8,nDen), nIorb(8,nDen), nScreen
type(DSBA_Type), intent(inout) :: FLT(nDen), KLT(nDen)
type(DSBA_Type), intent(in) :: Porb(nDen), PLT(nDen)
real(kind=wp), intent(in) :: FactXI, dmpk, dFmat
integer(kind=iwp) :: i, ia, iab, iabg, iag, iaSh, ib, iBatch, ibg, ibSh, iE, ik, iLoc, ioffa, iOffAB, ioffb, irc, ired1, IREDC, &
                     iS, iShp, ISYM, iSyma, IVEC2, iVrs, jDen, jK, jK_a, JNUM, JRED, JRED1, JRED2, jrs, jSym, jvc, JVEC, k, &
                     kOff(8,2), krs, kscreen, kSym, l, LFULL(2), LKsh, LKshp, LREAD, lSym, LWORK, MaxB, MaxRedT, MaxVecPerBatch, &
                     Mmax, mrs, mTvec, MUSED, MxBasSh, n1, nBatch, nMat, nnO, nRS, nT1, nT2, NumCV, NUMV, NumVT, nVec, nVrs, &
                     nOrb(8,2)
real(kind=wp) :: Fact, fcorr, LKThr, SKsh, tau(2), TCC1, TCC2, tcoul(2), TCR1, TCR2, TCS1, TCS2, TCX1, TCX2, texch(2), thrv(2), &
                 tmotr(2), TOTCPU, TOTCPU1, TOTCPU2, TOTWALL, TOTWALL1, TOTWALL2, tread(2), tscrn(2), TWC1, TWC2, TWR1, TWR2, &
                 TWS1, TWS2, TWX1, TWX2, TCO1, TCO2, TWO1, TWO2, tgsf(2), torb(2), &
                 TCA1, TCA2, TWA1, TWA2, talloc(2)
logical(kind=iwp) :: add, DoScreen
#ifdef _DEBUGPRINT_
logical(kind=iwp) :: Debug
#endif
character(len=50) :: CFmt
type(NDSBA_type) :: DiaH
type(L_Full_Type), target :: L_Full
type(LK_Map_Type) :: Map ! map of the current reduced set into L_Full (module Cho_LK_Map)
type(LK_Work_Type) :: LKW ! state passed to the LK kernels (module Cho_LK_Kernels)
! arrays the LK kernels access through the pointers in LKW
target :: AbsC, Faa, FaaB, Fia, iOffLab, Indx, InL, iShp_rs, KeepL, kOffSh, LabP, MLk, MLs, nnBfShp, SumAClk, SvShp, tThr, Ylk
type(V1), allocatable :: LabP(:,:)
logical(kind=iwp) :: Batch
logical(kind=iwp), allocatable :: InL(:,:), KeepL(:,:)
integer(kind=iwp) :: iOff, iSh, iThr, JNUM_Alloc, nK, nKSym(8), nO, nOMax, nThr
integer(kind=iwp), allocatable :: iOffLab(:)
integer(kind=iwp), allocatable :: Indx(:,:), iShp_rs(:), kOffSh(:,:), nnBfShp(:,:)
real(kind=wp), allocatable, target :: LabBig(:)
real(kind=wp), allocatable :: FaaB(:,:), MLs(:,:)
real(kind=wp), allocatable :: AbsC(:,:), Diag(:), Drs(:), Faa(:,:), Fia(:,:), Frs(:), KBuf(:,:), Lrs(:,:), MLk(:,:), SumAClk(:,:), &
                              SvShp(:,:), tThr(:,:,:), VJ(:), Ylk(:,:)
#ifdef _MOLCAS_MPP_
integer(kind=iwp) :: myJRED1, NNBSTMX, ntv0
real(kind=wp), allocatable :: DiagJ(:)
#endif
real(kind=wp), parameter :: FactCI = One
character(len=*), parameter :: SECNAM = 'CHO_LK_SCF'
integer(kind=iwp), external :: Cho_LK_MaxVecPerBatch
real(kind=wp), external :: Cho_LK_ScreeningThreshold, ddot_

#include "warnings.h"

!***********************************************************************
#ifdef _DEBUGPRINT_
Debug = .false. ! to avoid double printing in SCF-debug
#endif

IREDC = -1 ! unknown reduced set

iLoc = 3 ! use scratch location in reduced index arrays

if ((nDen /= 1) .and. (nDen /= 2)) then
  write(u6,*) SECNAM//'Invalid parameter nDen= ',nDen
  call abend()
end if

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
nT1 = 0
do jDen=1,nDen

  do ISYM=1,NSYM

    nOrb(iSym,jDen) = nForb(iSym,jDen)+nIorb(iSym,jDen)

    kOff(iSym,jDen) = nnO

    nnO = nnO+nOrb(iSym,jDen)

  end do

  nT1 = nT1+nnO*(2-jDen) ! tot # alpha orbitals

end do

nT2 = nnO-nT1

! Define max number of vectors to be treated in core at once

MaxVecPerBatch = Cho_LK_MaxVecPerBatch()

! Define the basic screening threshold

LKThr = Cho_LK_ScreeningThreshold(dFmat)

! Adjust the damping according to the Abs(Max offDiag FMOmat)
!tbp, may 2013: adjustment moved to Cho_LK_ScreeningThreshold
fcorr = dmpk
!tbp if (dFmat > zero) then
!tbp   if (dFmat < 1.0e3_wp*LKThr) then
!tbp     fcorr = dmpk*1.0e-2_wp
!tbp   end if
!tbp   if (dFmat <= LKThr) fcorr = fcorr*1.0e-2_wp
!tbp end if

tau(1) = (LKThr/max(1,nT1))*fcorr ! screening alpha Fock matrix
tau(2) = (LKThr/max(1,nT2))*fcorr ! screening beta Fock matrix

MaxRedT = MaxRed
call GAIGOP_SCAL(MaxRedT,'+')
if (Estimate) then
  do i=1,nDen
    tau(i) = tau(i)/MaxRedT
  end do
end if

!xtau(1) = sqrt(tau(1))
!xtau(2) = sqrt(tau(2))

! Vector MO transformation screening thresholds
NumVT = NumChT
call GAIGOP_SCAL(NumVT,'+')
thrv(1) = (sqrt(LKThr/(max(1,nT1)*NumVT)))*fcorr
thrv(2) = (sqrt(LKThr/(max(1,nT2)*NumVT)))*fcorr

call mma_allocate(DIAG,NNBSTRT(1),Label='DIAG')
DIAG(:) = Zero

#ifdef _MOLCAS_MPP_
if ((nProcs > 1) .and. Update .and. Is_Real_Par()) then
  NNBSTMX = 0
  do i=1,nSym
    NNBSTMX = max(NNBSTMX,NNBSTR(i,1))
  end do
  call mma_allocate(DiagJ,NNBSTMX,Label='DiagJ')
  DiagJ(:) = Zero
end if
#endif

! *************** Read the diagonal integrals (stored as 1st red set)
if (Update) call CHO_IODIAG(DIAG,2) ! 2 means "read"

! allocate memory for sqrt(D(a,b)) stored in full (squared) dim
call Allocate_DT(DiaH,nBas,nBas,nSym)
DiaH%A0(:) = Zero

! number of threads for the loop over orbitals
nThr = 1
#ifdef _OPENMP
nThr = omp_get_max_threads()
#endif

! allocate memory for the abs(C(l)[k]) (one per thread)
call mma_allocate(AbsC,[1,MaxB],[0,nThr-1],Label='AbsC')

! allocate memory for the Y(l)[k] vectors
call mma_allocate(Ylk,MaxB,nnO,Label='Ylk')

! allocate memory for the ML[k] list of largest elements in significant shells
call mma_allocate(MLk,nShell,nnO,Label='MLk')

! allocate memory for the list of  S:= sum_l abs(C(l)[k]) for each shell
call mma_allocate(SumAClk,nShell,nnO,Label='SumAClk')

! allocate memory for the Index array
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
Fia(:,:) = Zero
Faa(:,:) = Zero

! *** Determine S:= sum_l C(l)[k]^2  in each shell of C(a,k)
do jDen=1,nDen
  do kSym=1,nSym
    do jK=1,nOrb(kSym,jDen)
      jK_a = jK+kOff(kSym,jDen)

      do iaSh=1,nShell

        SKsh = zero
        iS = kOffSh(iaSh,kSym)+1
        iE = kOffSh(iaSh,kSym)+nBasSh(kSym,iaSh)
        do ik=iS,iE
          SKsh = SKsh+POrb(jDen)%SB(kSym)%A2(ik,jK)**2
        end do

        SumAClk(iaSh,jK_a) = SKsh

      end do

    end do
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
JNUM_Alloc = 0
call mma_allocate(tThr,[1,2],[1,3],[0,nThr-1],Label='tThr')
tThr(:,:,:) = Zero
nOMax = maxval(nOrb(1:nSym,1:nDen))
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

  ! ****************     MEMORY MANAGEMENT SECTION    *****************
  ! --------------------------------------------------------------
  ! compute memory needed to store at least 1 vector of JSYM
  ! half-transformed for a given MO-index k  --> La,[k]
  ! --------------------------------------------------------------
  mTvec = 0 ! mem for storing the half-transformed vec

  do l=1,nSym
    k = Mul(l,JSYM)
    Mmax = 0
    do jDen=1,nDen
      Mmax = max(Mmax,nForb(k,jDen)+nIorb(k,jDen))
    end do
    if (Mmax > 0) mTvec = max(mTvec,nBas(l))
  end do

  mTvec = max(mTvec,1)*max(nOMax,nThr) ! LabBig: one slot per orbital or thread

  ! ------------------------------------------------------------------
  ! ------------------------------------------------------------------

  JRED1 = InfVec(1,2,jSym)            ! red set of the 1st vec
  JRED2 = InfVec(NumCho(jSym),2,jSym) ! red set of the last vec
# ifdef _MOLCAS_MPP_
  myJRED1 = JRED1 ! first red set present on this node
  ntv0 = 0
# endif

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

        call mma_allocate(Drs,nRS,Label='Drs')
        call mma_allocate(Frs,nRS,Label='Frs')
        Drs(:) = Zero
        Frs(:) = Zero

      end if

      call mma_maxDBLE(LWORK)

      nVec = min((LWORK-LFULL(2))/(nRS+mTvec+LFULL(1)),min(nVrs,MaxVecPerBatch))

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
        ! Transform the density to reduced storage
        add = .false.
        nMat = 1
        call swap_full2rs(irc,iLoc,nRS,nMat,JSYM,PLT,Drs,add)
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
          rc = 77
          return
        end if

        call CWTIME(TCR2,TWR2)
        tread(1) = tread(1)+(TCR2-TCR1)
        tread(2) = tread(2)+(TWR2-TWR1)

        if (JSYM == 1) then
          ! ************ (alpha+beta) COULOMB CONTRIBUTION  ****************
          !
          ! Contraction with the density matrix
          ! -----------------------------------
          ! V{#J} <- V{#J}  +  sum_rs  L(rs,{#J}) * P(rs)
          !==========================================================

          call CWTIME(TCC1,TWC1)

          call mma_allocate(VJ,JNUM,Label='VJ')

          call DGEMV_('T',nRS,JNUM,ONE,Lrs,nRS,Drs,1,ZERO,VJ,1)

          ! FI(rs){#J} <- FI(rs){#J} + FactCI * sum_J L(rs,{#J})*V{#J}
          !===========================================================

          Fact = real(min(jVec-iVrs,1),kind=wp)

          call DGEMV_('N',nRS,JNUM,FactCI,Lrs,nRS,VJ,1,Fact,Frs,1)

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

            if (nOrb(kSym,jDen) < 1) cycle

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
            LKW%xtau = Zero
            LKW%thrv = thrv(jDen)
            LKW%fX = -FactXI
            LKW%ExactBound = .true.
            LKW%C => POrb(jDen)%SB(kSym)%A2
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
        nMat = 1
        do jDen=1,nDen
          call swap_rs2full(irc,iLoc,nRS,nMat,JSYM,FLT(jDen),Frs,add)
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
      DoScreen = (JRED < myJRED1) .or. (ntv0 >= Nscreen)
      if (DoScreen) ntv0 = 0
    end if
#   endif

  end do ! loop over red sets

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

            iabg = iTri(iag,ibg)

            FLT(jDen)%sb(iSym)%A1(iabg) = FLT(jDen)%sb(iSym)%A1(iabg)+KLT(jDen)%SB(iSym)%A1(iOffAB+iab)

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

          iabg = iag*(iag-1)/2+ibg

          FLT(jDen)%sb(iSym)%A1(iabg) = FLT(jDen)%sb(iSym)%A1(iabg)+KLT(jDen)%SB(iSym)%A1(iOffAB+iab)

        end do

      end do

    end do

  end do

end do

call mma_deallocate(Fia)
call mma_deallocate(Faa)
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
  write(u6,CFmt) 'Cholesky SCF timing from '//SECNAM
  write(u6,CFmt) '------------------------------------'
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
  write(u6,*)
  write(u6,'(2x,A26,2f10.2)') 'TOTAL                                     ',TOTCPU,TOTWALL
  write(u6,CFmt) '- - - - - - - - - - - - - - - - - - - - - - - - -'
  write(u6,*)

end if

! Print the Fock-matrix
#ifdef _DEBUGPRINT_
if (Debug) then ! to avoid double printing in SCF-debug

  write(u6,'(6X,A)') 'TEST PRINT FROM '//SECNAM
  write(u6,'(6X,A)')
  write(u6,'(6X,A)') '***** FOCK MATRIX AO-BASIS ***** '
  do jDen=1,nDen
    if (nDen == 2) then
      if (jden == 1) write(u6,'(6X,A)') '******** ALPHA SPIN ******** '
      if (jden == 2) write(u6,'(6X,A)') '******** BETA SPIN ********* '
    end if
    do ISYM=1,NSYM
      if (NBAS(ISYM) > 0) then
        write(u6,'(6X,A)')
        write(u6,'(6X,A,I2)') 'SYMMETRY SPECIES: ',ISYM
        call TRIPRT('','',FLT(jDen)%SB(iSym)%A1,NBAS(ISYM))
      end if
    end do
  end do

end if
#endif

rc = 0

return


end subroutine CHO_LK_SCF
