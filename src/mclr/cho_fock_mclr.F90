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
! Copyright (C) Mickael G. Delcey                                      *
!***********************************************************************

subroutine CHO_Fock_MCLR(DA,G2,W_JA,W_KA,W_FkA,CVa,W_CMO,nIsh,nAsh,LuAChoVec)
!***********************************************************************
!                                                                      *
!  Author : M. G. Delcey                                               *
!                                                                      *
!***********************************************************************

use Index_Functions, only: iTri
use Symmetry_Info, only: Mul
use Cholesky, only: InfVec, nBas, nBasSh, nDimRS, nShell, nSym, NumCho
use Data_Structures, only: Allocate_DT, Deallocate_DT, DSBA_Type, SBA_Type
use Cho_FockAct, only: FockAct_Coul, FockAct_ExchAcc, FockAct_ExchHalf, FockAct_G2, FockAct_G2Off, FockAct_QAcc, FockAct_Tra, &
                       FockAct_VecIO, VecIO_Read
use BLAS_wrappers, only: dgemm_
use stdalloc, only: mma_allocate, mma_deallocate, mma_maxDBLE
use Constants, only: Zero, One, Two, Half
use Definitions, only: wp, iwp, u6

#include "intent.fh"

implicit none
real(kind=wp), intent(in) :: DA(*), G2(*), W_CMO(*)
real(kind=wp), intent(_OUT_) :: W_JA(*), W_KA(*), W_FkA(*)
type(DSBA_type), intent(in) :: CVa
integer(kind=iwp), intent(in) :: nIsh(8), nAsh(8), LuAChoVec(8)
#include "warnings.h"
integer(kind=iwp) :: ia, iabg, iag, iaSh, iASQ(8,8,8), ib, iBatch, ibg, ibSh, iLoc, ioff, ioffa, ioffb, irc, IREDC, is, iSwap, &
                     iSym, iSyma, IVEC2, iVrs, JNUM, JRED, JRED1, JRED2, jS, jSym, JVEC, l, LREAD, LWORK, MaxVecPerBatch, mTvec, &
                     MUSED, nBatch, nG2, nMat, nRS, NumCV, NUMV, nVec, nVrs
logical(kind=iwp) :: add
type(DSBA_type) :: CMO, DAs, Fka, JA(1), KA, Scr
type(SBA_Type) :: Lpq(3) ! Lvb,J; Lvw,J (later Lbv',J); L~vw,J (layouts: module Cho_FockAct)
integer(kind=iwp), allocatable :: kOffSh(:,:)
real(kind=wp), allocatable :: Fab(:), Lrs(:,:)
real(kind=wp), parameter :: FactCI = -Two, FactXI = Half
integer(kind=iwp), external :: Cho_LK_MaxVecPerBatch

call Allocate_DT(JA(1),nBas,nBas,nSym,aCase='TRI',Ref=W_JA)
call Allocate_DT(KA,nBas,nBas,nSym,Ref=W_KA)
call Allocate_DT(FkA,nBas,nBas,nSym,Ref=W_FkA)
call Allocate_DT(CMO,nBas,nBas,nSym,Ref=W_CMO)
! DA and G2 come as full active matrices of FockGen: symmetry blocks only without symmetry (as the
! MCLR Cholesky code in general)
if (nSym /= 1) then
  write(u6,*) 'CHO_Fock_MCLR: not implemented with symmetry'
  call Abend()
end if
call Allocate_DT(DAs,nAsh,nAsh,nSym,Ref=DA)
call FockAct_G2Off(nSym,nAsh,iASQ,nG2)

! Compute Shell Offsets (MOs and transformed vectors)

call mma_allocate(kOffSh,nShell,nSym,Label='kOffSh')
do iSyma=1,nSym
  kOffSh(1,iSyma) = 0
  do iaSh=2,nShell ! kOffSh(iSh,iSym)
    kOffSh(iaSh,iSyma) = kOffSh(iaSh-1,iSyma)+nBasSh(iSyma,iaSh-1)
  end do
end do

! memory for the Q matrices --- temporary array
call Allocate_DT(Scr,nBas,nBas,nSym)
Scr%A0(:) = Zero

MaxVecPerBatch = Cho_LK_MaxVecPerBatch()
iSwap = 0 ! Lvb,J layout of the vectors on LuAChoVec

! Start looping!

do jSym=1,nSym
  NumCV = NumCho(jSym)
  call GAIGOP_SCAL(NumCV,'max')
  if (NumCV < 1) cycle

  iLoc = 3 ! use scratch location in reduced index arrays

  ! Estimate memory need

  mTvec = 0
  do l=1,nSym
    mTvec = mTvec+nAsh(Mul(l,JSYM))*nBas(l)*3
  end do

  JRED1 = InfVec(1,2,jSym)  ! red set of the 1st vec
  JRED2 = InfVec(NumCho(jSym),2,jSym) ! red set of the last vec

  ! entire red sets range for parallel run
  call GAIGOP_SCAL(JRED1,'min')
  call GAIGOP_SCAL(JRED2,'max')

  do JRED=JRED1,JRED2
    call Cho_X_nVecRS(JRED,JSYM,iVrs,nVrs)
    if (nVrs == 0) cycle
    if (nVrs < 0) then
      write(u6,*) 'CHO_FOCK_MCLR: Cho_X_nVecRS returned nVrs<0. STOP!',nVrs
      call Abend()
    end if
    call Cho_X_SetRed(irc,iLoc,JRED)
    ! set index arrays at iLoc
    if (irc /= 0) then
      write(u6,*) 'CHO_FOCK_MCLR: cho_X_setred non-zero return code. rc= ',irc
      call Abend()
    end if
    IREDC = JRED

    nRS = nDimRS(JSYM,JRED)
    if (jSym == 1) then
      call mma_allocate(Fab,nRS,Label='Fab')
      Fab(:) = Zero
    end if

    call mma_MaxDBLE(LWORK)
    nVec = min(LWORK/(nRS+mTvec+1),min(nVrs,MaxVecPerBatch))
    if (nVec < 1) then
      write(u6,*) 'CHO_FOCK_MCLR: Insufficient memory for batch'
      write(u6,*) 'LWORK= ',LWORK
      write(u6,*) 'min. mem. need= ',nRS+mTvec+1
      write(u6,*) 'nRS= ',nRS
      write(u6,*) 'mTvec= ',mTvec
      write(u6,*) 'jsym= ',jsym
      call Quit(_RC_MEMORY_ERROR_)
      nBatch = -9999  ! dummy assignment
    end if
    LREAD = nRS*nVec

    call mma_allocate(Lrs,nRS,nVec,Label='Lrs')

    nBatch = (nVrs-1)/nVec+1

    do iBatch=1,nBatch

      if (iBatch == nBatch) then
        JNUM = nVrs-nVec*(nBatch-1)
      else
        JNUM = nVec
      end if
      !*****************************************************************
      !                                                                *
      !     START WORKING                                              *
      !                                                                *
      !*****************************************************************

      ! Read Cholesky vector

      JVEC = nVec*(iBatch-1)+iVrs
      IVEC2 = JVEC-1+JNUM

      call CHO_VECRD(Lrs,LREAD,JVEC,IVEC2,JSYM,NUMV,IREDC,MUSED)

      if ((NUMV <= 0) .or. (NUMV /= JNUM)) return

      ! Half-transformed active vectors Lvb,J of this batch (from LuAChoVec, written by
      ! CHO_LK_MCLR) and the active terms (module Cho_FockAct)
      call Allocate_DT(Lpq(1),nAsh,nBas,JNUM,JSYM,nSym,iSwap)
      call Allocate_DT(Lpq(2),nAsh,nAsh,JNUM,JSYM,nSym,iSwap)
      call Allocate_DT(Lpq(3),nAsh,nAsh,JNUM,JSYM,nSym,iSwap)
      call FockAct_VecIO(VecIO_Read,LuAChoVec(JSYM),Lpq(1),JVEC,JSYM,nSym,nAsh,nBas,JNUM,NumCho(JSYM))

      ! Lvw,J = sum_b Lvb,J * C(w,b)
      call FockAct_Tra(Lpq(1),CVa,Lpq(2),JSYM,nSym,nAsh,nBas,JNUM)
      ! Coulomb term of the active Fock matrix
      if (JSYM == 1) call FockAct_Coul(Lpq(2),DAs,Lrs,nRS,FactCI=FactCI,Frs=Fab,JSYM=JSYM,nSym=nSym,nAsh=nAsh,JNUM=JNUM)
      ! Q matrix Qpx = Lpy Lvw Gxyvw
      call FockAct_G2(Lpq(2),G2,nG2,iASQ,Lpq(3),JSYM,nSym,nAsh,JNUM)
      call FockAct_QAcc(Lpq(1),Lpq(3),Scr,JSYM,nSym,nAsh,nBas,JNUM)
      ! Exchange term of the active Fock matrix
      call Deallocate_DT(Lpq(2))
      call Allocate_DT(Lpq(2),nAsh,nBas,JNUM,JSYM,nSym,iSwap)
      call FockAct_ExchHalf(Lpq(1),DAs,Lpq(2),JSYM,nSym,nAsh,nBas,JNUM)
      call FockAct_ExchAcc(Lpq(2),Lpq(1),FactXI=FactXI,K=KA,JSYM=JSYM,nSym=nSym,nAsh=nAsh,nBas=nBas,JNUM=JNUM)

      call Deallocate_DT(Lpq(3))
      call Deallocate_DT(Lpq(2))
      call Deallocate_DT(Lpq(1))

      ! All good things come to an end

    end do  ! end batch loop

    ! backtransform fock matrix to full storage
    if (JSYM == 1) then
      add = .true.
      nMat = 1
      call swap_rs2full(irc,iLoc,nRS,nMat,JSYM,JA,Fab,add)
      call mma_deallocate(Fab)
    end if
    call mma_deallocate(Lrs)
  end do  ! loop over red sets
end do    ! loop over JSYM
!***********************************************************************
!                                                                      *
!     POST PROCESSING                                                  *
!                                                                      *
!***********************************************************************
!
! Accumulate Coulomb and Exchange contributions

do iSym=1,nSym

  do iaSh=1,nShell
    ioffa = kOffSh(iaSh,iSym)

    do ibSh=1,nShell

      ioffb = kOffSh(ibSh,iSym)

      do ib=1,nBasSh(iSym,ibSh)
        do ia=1,nBasSh(iSym,iaSh)
          !MGD warning with sym

          iag = ioffa+ia
          ibg = ioffb+ib
          iabg = iTri(iag,ibg)

          FkA%SB(iSym)%A2(iag,ibg) = JA(1)%SB(iSym)%A1(iabg)+KA%SB(iSym)%A2(iag,ibg)+KA%SB(iSym)%A2(ibg,iag)
        end do
      end do
    end do
  end do
end do

call Deallocate_DT(JA(1))
call Allocate_DT(JA(1),nBas,nBas,nSym,Ref=W_JA)

! Transform Fock and Q matrix to MO basis

do iS=1,nSym
  jS = iS
  if (nBas(iS) /= 0) then
    call DGEMM_('T','N',nBas(jS),nBas(iS),nBas(iS),One,FkA%SB(iS)%A2,nBas(iS),CMO%SB(iS)%A2,nBas(iS),Zero,JA(1)%SB(iS)%A2,nBas(jS))
    FkA%SB(is)%A2(:,:) = Zero
    call DGEMM_('T','N',nBas(jS),nIsh(jS),nBas(iS),One,JA(1)%SB(iS)%A2,nBas(iS),CMO%SB(jS)%A2,nBas(jS),Zero,FkA%SB(iS)%A2,nBas(jS))
    !ioff = nIsh(iS)+1
    iOff = 1+nIsh(iS)*nBas(iS)
    call DGEMM_('T','N',nBas(jS),nAsh(iS),nBas(jS),One,CMO%SB(iS)%A2,nBas(jS),Scr%SB(iS)%A2,nBas(jS),Zero,FkA%SB(iS)%A1(iOff:), &
                nBas(jS))
  end if
end do
!***********************************************************************
!                                                                      *
!     TERMINATING                                                      *
!                                                                      *
!***********************************************************************
call deallocate_DT(Scr)
call mma_deallocate(kOffSh)
call Deallocate_DT(CMO)
call Deallocate_DT(DAs)
call Deallocate_DT(FkA)
call Deallocate_DT(KA)
call Deallocate_DT(JA(1))

return

end subroutine CHO_Fock_MCLR
