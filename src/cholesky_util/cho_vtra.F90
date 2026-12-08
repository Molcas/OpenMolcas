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

subroutine CHO_VTRA(irc,scr,lscr,jVref,JVEC1,JNUM,NUMV,JSYM,IREDC,iSwap,nDen,kDen,MOs,ChoT)
!********************************************************
! Author: F. Aquilante
!
! Purpose:  SCR(lscr) contains JNUM cholesky vectors
!           starting from JVEC1 and stored in reduced
!           sets. The routine performs an MOs half transformation
!           of these elements in a set of target
!           arrays, ChoT, identified the data type SBA_Type.
!           In the target arrays, the vectors are
!           stored in full dimension and as a
!           subset of a a given NUMV number of vectors.
!
! Input:
!     jVref =  index of the first vector to be transformed
!              computed wrt to the first vector in the
!              target arrays (see calling routine)
!
!     Jvec1 =  first vector to be transformed
!     JNum  =  # of vectors to be transformed
!
!     NumV  =  total # of vectors in the target arrays
!
!     nDen  =  total # of densities to which MOs refer
!     kDen  =  first density to be treated
!
!     iSwap :   = 0   L(k,b,J) is returned
!               = 1   L(a,k,J) is returned
!               = 2   L(k,J,b) is returned
!               = 3   L(a,J,k) is returned
!
!     IREDC :  reduced set in core at the moment of
!              the first call to the routine.
!              Can be set to -1 by the calling routine
!
!********************************************************

use Symmetry_Info, only: Mul
use Cholesky, only: iBas, iiBstR, IndRed, InfVec, iRS2F, nBas, nDimRS, nnBstR, nSym
use Data_Structures, only: DSBA_Type, SBA_Type
use BLAS_wrappers, only: daxpy_
use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: One, Half
use Definitions, only: wp, iwp, u6

implicit none
integer(kind=iwp), intent(out) :: irc
integer(kind=iwp), intent(in) :: lScr, jVref, JVEC1, JNUM, NUMV, JSYM, iSWap, nDen, kDen
real(kind=wp), intent(in) :: Scr(lscr)
integer(kind=iwp), intent(inout) :: IREDC
type(DSBA_Type), intent(in) :: MOs(nDen)
type(SBA_Type), intent(inout) :: ChoT(nDen)
integer(kind=iwp) :: iDen, iLoc, iSym, JRED, JVEC, n1, NREAD
logical(kind=iwp) :: SameRS
integer(kind=iwp), allocatable :: nPorb(:,:)
real(kind=wp), parameter :: Fac(0:1) = [Half,One]
character(len=*), parameter :: SECNAM = 'CHO_VTRA'
integer(kind=iwp), external :: cho_isao

call mma_allocate(nPorb,8,nDen,Label='nPorb')
do iDen=1,nDen
  do iSym=1,nSym
    if (associated(MOs(iDen)%SB(iSym)%A2)) then
      nPorb(iSym,iDen) = size(MOs(iDen)%SB(iSym)%A2,1,kind=iwp)
    else
      nPorb(iSym,iDen) = 0
    end if
  end do
end do

!*********************************************************
!
! From Reduced sets to half-MOs full storage
! ------------------------------------------
!
! iSwap = 0
!
!  L{a,b,J} ---> L(p,b,J)   ! stride-1 transformation
!
! iSwap = 1
!
!  L{a,b,J} ---> L(a,q,J)
!
! iSwap = 2
!
!  L{a,b,J} ---> L(p,J,b)   ! stride-1 transformation
!
! iSwap = 3
!
!  L{a,b,J} ---> L(a,J,q)
!*********************************************************

iLoc = 3 ! use scratch location in reduced index arrays

if ((iSwap < 0) .or. (iSwap > 3)) then
  write(u6,*) SECNAM//': invalid argument. Iswap= ',Iswap
  call mma_deallocate(nPorb)
  irc = 66
  return
end if

! The vectors are independent: vector JVEC updates only its own slice LVEC = JVEC-1+JVREF of
! ChoT, for every iSwap. When the vectors of the batch all belong to one reduced set (as in the
! batches of the LK routines), the index arrays at iLoc are set once, before the parallel region,
! and the vectors are transformed in parallel. Otherwise they are transformed one at a time,
! setting the reduced set of each.
JRED = InfVec(JVEC1,2,jSym)
SameRS = all(InfVec(JVEC1:JVEC1+JNUM-1,2,jSym) == JRED)
if (SameRS) then
  if (JRED /= IREDC) then ! JRED is not the rs in core
    call Cho_X_SetRed(irc,iLoc,JRED) !set indx arrays at iLoc
    IREDC = JRED
  end if
  n1 = nDimRS(jSym,JRED)
  ! thread safe: each JVEC writes only its own slice of ChoT (VTra_Vec); the rest is read only
!$omp parallel do default(none) shared(JNUM,n1) private(JVEC) schedule(static) if(JNUM > 1)
  do JVEC=1,JNUM
    call VTra_Vec(JVEC,(JVEC-1)*n1)
  end do
!$omp end parallel do
else
  NREAD = 0
  do JVEC=1,JNUM   ! Relative index in the JNUM batch
    JRED = InfVec(JVEC-1+JVEC1,2,jSym)
    if (JRED /= IREDC) then ! JRED is not the rs in core
      call Cho_X_SetRed(irc,iLoc,JRED) !set indx arrays at iLoc
      IREDC = JRED
    end if
    call VTra_Vec(JVEC,NREAD)
    NREAD = NREAD+nDimRS(jSym,JRED)
  end do
end if

call mma_deallocate(nPorb)
irc = 0

contains

subroutine VTra_Vec(JVEC,kscr0)
! Half transformation of vector JVEC of the batch (elements Scr(kscr0+1:kscr0+nnBstR(jSym,iLoc)),
! reduced set at iLoc) for the layout iSwap:
!   L(k,c,J), k >= c stored (JSYM = 1) or Sym(k) > Sym(c), contributes
!   C(p,c) * L(k,c,J) at AO index k and C(p,k) * L(k,c,J) at AO index c (see VTra_Add).
! For JSYM = 1 the diagonal elements (k = c) are scaled by 1/2, as both terms add to the same
! element. Writes only slice LVEC = JVEC-1+JVREF of ChoT: thread safe for distinct JVEC.
! Host variables used: Scr, jSym, iLoc, JVREF (read), ChoT (slice LVEC updated, via VTra_Add).

  integer(kind=iwp), intent(in) :: JVEC, kscr0
  integer(kind=iwp) :: iag, ias, ibg, ibs, iRab, iSyma, iSymb, jRab, kRab, kscr, LVEC
  real(kind=wp) :: xfd

  LVEC = JVEC-1+JVREF  ! Relative index in the NUMV batch
  kscr = kscr0

  do jRab=1,nnBstR(jSym,iLoc)

    kRab = iiBstr(jSym,iLoc)+jRab
    iRab = IndRed(kRab,iLoc)

    iag = iRS2F(1,iRab)  !global address
    ibg = iRS2F(2,iRab)

    iSyma = cho_isao(iag)  !symmetry block
    iSymb = Mul(jSym,iSyma) ! Sym(a) >= Sym(b); equal if JSYM = 1

    kscr = kscr+1

    ias = iag-ibas(iSyma)  !address within that symm block
    ibs = ibg-ibas(iSymb)

    if (JSYM == 1) then  ! L(a,b,J)=L(b,a,J); only a >= b present
      xfd = Fac(min(abs(ias-ibs),1)) !fac for diagonal elements
      call VTra_Add(LVEC,iSyma,ias,iSyma,ibs,xfd*Scr(kscr))
      call VTra_Add(LVEC,iSyma,ibs,iSyma,ias,xfd*Scr(kscr))
    else
      call VTra_Add(LVEC,iSymb,ibs,iSyma,ias,Scr(kscr))
      call VTra_Add(LVEC,iSyma,ias,iSymb,ibs,Scr(kscr))
    end if

  end do  ! jRab loop

end subroutine VTra_Vec

subroutine VTra_Add(LVEC,sK,k,sC,c,f)
! Adds f*C(p,c) for all MOs p (symmetry sC, AO index c) to the element of vector LVEC with the
! kept AO index k (symmetry sK), for each density jDen = kDen..nDen, in the layout of iSwap:
!   iSwap = 0: ChoT%SB(sC)%A3(p,k,LVEC)            L(p,k,J)
!   iSwap = 1: ChoT%SB(sK)%A2(k+nBas(sK)*(p-1),LVEC)  L(k,p,J)
!   iSwap = 2: ChoT%SB(sC)%A3(p,LVEC,k)            L(p,J,k)
!   iSwap = 3: ChoT%SB(sK)%A1 at k+nBas(sK)*((LVEC-1)+NUMV*(p-1))  L(k,J,p)
! Blocks that are not associated are skipped. Host variables used: iSwap, kDen, nDen, MOs, nPorb,
! nBas, NUMV (read), ChoT (updated).

  integer(kind=iwp), intent(in) :: LVEC, sK, k, sC, c
  real(kind=wp), intent(in) :: f
  integer(kind=iwp) :: iE, ij, jDen

  do jDen=kDen,nDen
    select case (iSwap)
      case (0)
        if (.not. associated(ChoT(jDen)%SB(sC)%A3)) cycle
        ChoT(jDen)%SB(sC)%A3(:,k,LVEC) = ChoT(jDen)%SB(sC)%A3(:,k,LVEC)+f*MOs(jDen)%SB(sC)%A2(:,c)
      case (1)
        if (.not. associated(ChoT(jDen)%SB(sK)%A2)) cycle
        iE = size(ChoT(jDen)%SB(sK)%A2,1,kind=iwp)
        call DAXPY_(nPorb(sC,jDen),f,MOs(jDen)%SB(sC)%A2(:,c),1,ChoT(jDen)%SB(sK)%A2(k:iE,LVEC),nBas(sK))
      case (2)
        if (.not. associated(ChoT(jDen)%SB(sC)%A3)) cycle
        ChoT(jDen)%SB(sC)%A3(:,LVEC,k) = ChoT(jDen)%SB(sC)%A3(:,LVEC,k)+f*MOs(jDen)%SB(sC)%A2(:,c)
      case default ! (3)
        if (.not. associated(ChoT(jDen)%SB(sK)%A1)) cycle
        ij = k+nBas(sK)*(LVEC-1)
        call DAXPY_(nPorb(sC,jDen),f,MOs(jDen)%SB(sC)%A2(:,c),1,ChoT(jDen)%SB(sK)%A1(ij:),nBas(sK)*NUMV)
    end select
  end do

end subroutine VTra_Add

end subroutine CHO_VTRA
