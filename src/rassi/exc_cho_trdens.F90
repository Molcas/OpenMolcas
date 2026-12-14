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
! Copyright (C) 2015, Francesco Aquilante                              *
!               2015, Francesco Segatta                                *
!               2022-2024,2026, Andy Kaiser                            *
!***********************************************************************

subroutine Exc_Cho_TrDens(irc,DLT,istate,jstate,p1ex)
!
! Author:  F. Aquilante and F. Segatta, Bologna ca. Oct 2015
! Modified by A. Kaiser, 2022
! Exciton version of CHO_TRDENS (src/cholesky_util)
!
! Coulomb term from TDMAT (level 2 BLAS) from Cholesky vectors
!   V(J) = sum_gd  TDMAT(gd) * L(gd,J)                 -> item ExcWK of the monomer file
!
! p1ex (keywords P1EX/KCOUL), dimer run (AUXRFIL2 present), first state pair only:
!   Cholesky vectors in the MO bases of the monomers (CMOs from the monomer files EXCMON1/2),
!   L(k,l,J) = sum_ab  C_X(k,a) * L(a,b,J) * C_Y(l,b)   -> word-addressable DA file EXCCHO:
!     word 1             : dimX = nBas^2*NumCho (as real)
!     words 2+(i-1)*dimX : block i of length dimX, i = 1..4 for AA, BB, BA, AB
!   read by prep_sapt in the same RASSI run
!
! The vectors are processed in reduced sets and batches; all files are opened once and the
! blocks are appended in the order of the vectors.
!
!***********************************************************************

use Cholesky, only: InfVec, nBas, nDimRS, nSym, NumCho, timings
use Data_Structures, only: Allocate_DT, Deallocate_DT, DSBA_Type, SBA_Type
use Exc_IO, only: Exc_GetR, Exc_PutR, ExcCMO, ExcWK
use BLAS_wrappers, only: dgemm_, dgemv_
use stdalloc, only: mma_allocate, mma_deallocate, mma_maxDBLE
use Constants, only: Zero, One
use Definitions, only: wp, iwp, u6

implicit none
integer(kind=iwp), intent(out) :: irc
type(DSBA_Type), intent(in) :: DLT(1)
integer(kind=iwp), intent(in) :: istate, jstate
logical(kind=iwp), intent(in) :: p1ex
integer(kind=iwp) :: dimX, iAdMO(4), iAddr, iBatch, iCase, iFil, iLoc, IREDC, iSwap, iSym, IVEC2, iVrs, JNUM, JRED, JRED_, iWK, &
                     JRED1, JRED2, JSYM, JVEC, kMOs, LREAD, LuCho, LWork, mBatch, MUSED, mVec, nBatch, nBas2, nDen, nMOs, nRS, &
                     nSet, NUMV, nVec, nVrs
real(kind=wp) :: dimX_real(1), TCC1, TCC2, tcoul(2), TCR1, TCR2, TOTCPU, TOTCPU1, TOTCPU2, TOTWALL, TOTWALL1, TOTWALL2, tread(2), &
                 TWC1, TWC2, TWR1, TWR2
logical(kind=iwp) :: add, aux2, DoMO, DoRead
character(len=50) :: CFmt
type(DSBA_Type) :: CMOA(1), CMOB(1)
type(SBA_Type) :: CVMO(1), HTCV(1)
real(kind=wp), allocatable :: Drs(:), Lrs(:), VJ(:), WK(:)
character(len=*), parameter :: SECNAM = 'Exc_Cho_TrDens'
integer(kind=iwp), external :: isFreeUnit

irc = 0

IREDC = -1
iSym = 1
iCase = 0
kMOs = 1
nMOs = 1
DoRead = .false.

! For Coulomb only, the vectors symmetry is restricted to 1
JSYM = 1
if (NumCho(JSYM) < 1) return

! Coulomb intermediate of all vectors, collected over the reduced sets and batches
call mma_allocate(WK,NumCho(JSYM),Label='WK')
iWK = 0

nBas2 = nBas(iSym)*nBas(iSym)
dimX = nBas2*NumCho(JSYM)

! the MO Cholesky vectors are only needed in the dimer run, for the first state pair
inquire(file='AUXRFIL2',exist=aux2)
DoMO = p1ex .and. aux2 .and. (istate == 1) .and. (jstate == 1)
if (DoMO) then
  call Allocate_DT(CMOA(1),nBas,nBas,nSym,Label='CMOA')
  call Allocate_DT(CMOB(1),nBas,nBas,nSym,Label='CMOB')
  call Read_CMO(1,CMOA)
  call Read_CMO(2,CMOB)
  ! word addressable (addresses in real words): header dimX, then the blocks AA, BB, BA, AB;
  ! within a block the vectors of all batches follow each other without gaps
  LuCho = isFreeUnit(10)
  call DaName_WA(LuCho,'EXCCHO')
  dimX_real(1) = real(dimX,kind=wp)
  iAddr = 0
  call dDaFile(LuCho,1,dimX_real,1,iAddr)
  do iFil=1,4
    iAdMO(iFil) = 1+(iFil-1)*dimX
  end do
end if

! memory per vector in addition to the reduced vector and V(J): MO transformation
mVec = 0
if (DoMO) mVec = mVec+2*nBas2
nSet = 0
mBatch = 0

call CWTIME(TOTCPU1,TOTWALL1) ! start clock for total time

! 1 --> CPU   2 --> Wall
tread(:) = Zero ! time for reading the vectors
tcoul(:) = Zero ! time for computing Coulomb

iLoc = 3 ! use scratch location in reduced index arrays

JRED1 = InfVec(1,2,jSym)            ! red set of the 1st vec
JRED2 = InfVec(NumCho(jSym),2,jSym) ! red set of the last vec

do JRED=JRED1,JRED2

  ! Memory management section -----------------------------
  call Cho_X_nVecRS(JRED,JSYM,iVrs,nVrs)

  if (nVrs == 0) cycle

  if (nVrs < 0) then
    write(u6,*) SECNAM//': Cho_X_nVecRS returned nVrs < 0. STOP!!'
    call abend()
  end if

  call Cho_X_SetRed(irc,iLoc,JRED) ! set index arrays at iLoc
  if (irc /= 0) then
    write(u6,*) SECNAM//'cho_X_setred non-Zero return code. rc= ',irc
    call abend()
  end if

  nRS = nDimRS(JSYM,JRED)

  call mma_allocate(Drs,nRS,Label='Drs')
  Drs(:) = Zero

  call mma_maxDBLE(LWork)
  nVec = min(LWORK/(nRS+1+mVec),nVrs)

  if (nVec < 1) then
    write(u6,*) SECNAM//': Insufficient memory for batch'
    write(u6,*) 'LWORK= ',LWORK
    write(u6,*) 'min. mem. need= ',nRS+1+mVec
    irc = 33
    call Abend()
  end if

  LREAD = nRS*nVec

  call mma_allocate(Lrs,LREAD,Label='Lrs')
  call mma_allocate(VJ,nVec,Label='VJ')

  ! Transform the density to reduced storage
  add = .false.
  nDen = 1
  call swap_full2rs(irc,iLoc,nRS,nDen,JSYM,DLT,Drs,add)

  nBatch = (nVrs-1)/nVec+1
  nSet = nSet+1
  mBatch = max(mBatch,nBatch)

  do iBatch=1,nBatch

    if (iBatch == nBatch) then
      JNUM = nVrs-nVec*(nBatch-1)
    else
      JNUM = nVec
    end if

    JVEC = nVec*(iBatch-1)+iVrs
    IVEC2 = JVEC-1+JNUM

    call CWTIME(TCR1,TWR1)
    JRED_ = JRED
    call CHO_VECRD(Lrs,LREAD,JVEC,IVEC2,JSYM,NUMV,JRED_,MUSED)
    if ((NUMV <= 0) .or. (NUMV /= JNUM)) then
      write(u6,*) SECNAM//': reading of the Cholesky vectors failed, NUMV, JNUM =',NUMV,JNUM
      call Abend()
    end if

    call CWTIME(TCR2,TWR2)
    tread(1) = tread(1)+(TCR2-TCR1)
    tread(2) = tread(2)+(TWR2-TWR1)

    ! ************ BEGIN COULOMB CONTRIBUTION  ****************
    !
    ! Computing the intermediate vector V(J)
    !
    ! Contraction with the density matrix
    ! -----------------------------------
    ! V{#J} <- V{#J}  +  sum_rs  L(rs,{#J}) * D(rs)
    !==========================================================

    call CWTIME(TCC1,TWC1)

    call DGEMV_('T',nRS,JNUM,One,Lrs,nRS,Drs,1,Zero,VJ,1)

    ! Coulomb intermediate of this batch
    WK(iWK+1:iWK+JNUM) = VJ(1:JNUM)
    iWK = iWK+JNUM

    call CWTIME(TCC2,TWC2)
    tcoul(1) = tcoul(1)+(TCC2-TCC1)
    tcoul(2) = tcoul(2)+(TWC2-TWC1)

    ! ************ CHOLESKY VECTORS IN THE MONOMER MO BASES ****

    if (DoMO) then

      call Allocate_DT(HTCV(1),nBas,nBas,nVec,JSYM,nSym,iCase,Label='htcv')
      call Allocate_DT(CVMO(1),nBas,nBas,nVec,JSYM,nSym,iCase,Label='cvmo')

      call Trafo_MO(CMOA,CMOA,1)
      call Trafo_MO(CMOB,CMOB,2)
      call Trafo_MO(CMOB,CMOA,3)
      call Trafo_MO(CMOA,CMOB,4)

      call Deallocate_DT(HTCV(1))
      call Deallocate_DT(CVMO(1))

    end if

  end do  !end batch loop

  ! free memory
  call mma_deallocate(VJ)
  call mma_deallocate(Lrs)
  call mma_deallocate(Drs)

end do ! loop over red sets

if (iWK /= NumCho(JSYM)) then
  write(u6,*) SECNAM//': number of Cholesky vectors processed',iWK,' /= NumCho',NumCho(JSYM)
  call Abend()
end if
call Exc_PutR(ExcWK,istate,jstate,WK,NumCho(JSYM))
call mma_deallocate(WK)
if (DoMO) then
  do iFil=1,4
    if (iAdMO(iFil) /= 1+iFil*dimX) then
      write(u6,*) SECNAM//': MO Cholesky block',iFil,' incomplete:',iAdMO(iFil)-1-(iFil-1)*dimX,' /=',dimX
      call Abend()
    end if
  end do
  call DACLOS(LuCho)
  call Deallocate_DT(CMOA(1))
  call Deallocate_DT(CMOB(1))
end if
if ((istate == 1) .and. (jstate == 1) .and. ((nSet > 1) .or. (mBatch > 1))) &
  write(u6,'(1X,A,I0,A,I0,A)') SECNAM//': Cholesky vectors processed in ',nSet,' reduced set(s), up to ',mBatch, &
                               ' batch(es) per set'

call CWTIME(TOTCPU2,TOTWALL2)
TOTCPU = TOTCPU2-TOTCPU1
TOTWALL = TOTWALL2-TOTWALL1

! Write out timing information
if (timings) then

  CFmt = '(2x,A)'
  write(u6,*)
  write(u6,CFmt) 'Cholesky SCF timing from '//SECNAM
  write(u6,CFmt) '-----------------------------------------'
  write(u6,*)
  write(u6,CFmt) '- - - - - - - - - - - - - - - - - - - - - - - - -'
  write(u6,CFmt) 'Fock matrix construction        CPU       WALL   '
  write(u6,CFmt) '- - - - - - - - - - - - - - - - - - - - - - - - -'

  write(u6,'(2x,A26,2f10.2)') 'READ VECTORS                              ',tread(1),tread(2)
  write(u6,'(2x,A26,2f10.2)') 'COULOMB                                   ',tcoul(1),tcoul(2)
  write(u6,'(2x,A26,2f10.2)') 'TOTAL                                     ',TOTCPU,TOTWALL
  write(u6,CFmt) '- - - - - - - - - - - - - - - - - - - - - - - - -'
  write(u6,*)

end if

irc = 0

contains

subroutine Read_CMO(iMon,CMO)

  ! CMOs of monomer iMon in the dimer basis, written by exctdm

  integer(kind=iwp), intent(in) :: iMon
  type(DSBA_Type), intent(inout) :: CMO(1)

  call Exc_GetR(iMon,ExcCMO,0,0,CMO(1)%A0,nBas(1)*nBas(1))

end subroutine Read_CMO

subroutine Trafo_MO(C1,C2,jFil)

  ! L(k,l,J) = sum_ab  C1(k,a) * L(a,b,J) * C2(l,b) for the vectors of this batch,
  ! appended to block jFil (1 AA, 2 BB, 3 BA, 4 AB) of the file EXCCHO

  type(DSBA_Type), intent(in) :: C1(1), C2(1)
  integer(kind=iwp), intent(in) :: jFil
  integer(kind=iwp) :: iv

  ! first half transformation  L(k,b,J) = sum_a  C1(k,a) * L(a,b,J)  (Cho_X_getVtra zeroes HTCV)
  iSwap = 0
  call Cho_X_getVtra(irc,Lrs,LREAD,JVEC,JNUM,JSYM,iSwap,IREDC,nMOs,kMOs,C1,HTCV,DoRead)
  ! second half transformation  L(k,l,J) = sum_b  L(k,b,J) * C2(l,b)
  do iv=1,JNUM
    call DGEMM_('N','T',nBas(1),nBas(1),nBas(1),One,HTCV(1)%SB(1)%A3(:,:,iv),nBas(1),C2(1)%SB(1)%A2,nBas(1),Zero, &
                CVMO(1)%SB(1)%A3(:,:,iv),nBas(1))
  end do

  call dDaFile(LuCho,1,CVMO(1)%A0,nBas2*JNUM,iAdMO(jFil))

end subroutine Trafo_MO

end subroutine Exc_Cho_TrDens
