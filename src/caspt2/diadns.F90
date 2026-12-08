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
! Copyright (C) 1994, Per Ake Malmqvist                                *
!***********************************************************************
!--------------------------------------------*
! 1994  PER-AAKE MALMQUIST                   *
! DEPARTMENT OF THEORETICAL CHEMISTRY        *
! UNIVERSITY OF LUND                         *
! SWEDEN                                     *
!--------------------------------------------*

subroutine DIADNS(ISYM,ICASE,NROW,NCOL,VEC1,VEC2,COL1,COL2,DPT2,nDPT2,LIST,mList)
! Compute diagonal-block contribs to a trans density matrix.
! Vector blocks are in spectral resolution basis (ON).
! Each square matrix block of density matrix elements is
! computed and stored in full, even if VEC1=VEC2.
! Present implementation does not compute active-active
! contributions. This should be added in a separate routine,
! since it requires transformation to standard (Non-ON) basis.

! VEC1 and VEC2 hold NROW rows of the vectors, (NROW,NIS), and COL1 and COL2 hold NCOL columns of the vectors, (NIN,NCOL)
! A serial run passes all the rows and all the columns (VEC1 = COL1 and VEC2 = COL2).
! A parallel run passes those of the rank, and DPT2 is a partial sum.

use Symmetry_Info, only: Mul
use caspt2_global, only: do_grad
use EQSOLV, only: LLIST, NLIST
use Sigma_data, only: IFTEST, INCX1, INCX2, INCX3, INCY1, INCY2, LEN1, NLST1, VAL1
use Orbital_Spaces, only: NASH
use caspt2_module, only: NAGEB, NAGTB, NIGEJ, NIGTJ, NIMX, NINDEP, NISH, NISUP, NORB, NSMX, NSSH, NSYM
use BLAS_wrappers, only: daxpy_, ddot_, dgemm_
use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Zero, One, Two
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: ISYM, ICASE, NROW, NCOL, nDPT2, mList, LIST(mList)
real(kind=wp), intent(in) :: VEC1(NROW*NISUP(ISYM,ICASE)), VEC2(NROW*NISUP(ISYM,ICASE)), COL1(NINDEP(ISYM,ICASE)*NCOL), &
                             COL2(NINDEP(ISYM,ICASE)*NCOL)
real(kind=wp), intent(inout) :: DPT2(nDPT2)
integer(kind=iwp) :: IA, IDAB, IDII, IDIJ, IDTU, III, IJ, ILST, IOFDAB(8), IOFDIJ(8), IPAIR, IS, ISYMA, ISYMC, ISYMCA, ISYMI, &
                     ISYMK, ISYMKI, IX, IY, IYOFF, JEND, JSTA, K, LLST1, LLSTK, NA, NAKI, NB, NC, NCA, NCAMX, NCAY, NI, NICA, NIN, &
                     NIS, NK, NKI, NKIY, NLST, NO, NOA, NOI, NS, NX
real(kind=wp) :: OVL
real(kind=wp), allocatable :: X1(:), X2(:)
! Largest unfolded array of the virtual part of case H (reals); the result does not depend on it
integer(kind=iwp), parameter :: MxUnfold = 2**23
real(kind=wp), parameter :: SQR2 = sqrt(Two)

NIN = NINDEP(ISYM,ICASE)
if (NIN == 0) return
NIS = NISUP(ISYM,ICASE)
if (NIS == 0) return

IFTEST = 0
! Set up various offset arrays:
IDIJ = 0
do IS=1,NSYM
  NI = NISH(IS)
  NA = NASH(IS)
  NO = NORB(IS)
  IDTU = IDIJ+NO*NI+NI
  IDAB = IDTU+NO*NA+NA
  IOFDIJ(IS) = IDIJ
  IOFDAB(IS) = IDAB
  IDIJ = IDIJ+NO*NO
end do

! Core contribution:
if (.not. do_grad) then
  OVL = DDOT_(size(VEC1,kind=iwp),VEC1,1,VEC2,1)
  do IS=1,NSYM
    NI = NISH(IS)
    NO = NORB(IS)
    IDII = IOFDIJ(IS)+1
    do III=1,NI
      DPT2(IDII) = DPT2(IDII)+Two*OVL
      IDII = IDII+NO+1
    end do
  end do
end if

LLST1 = 0 ! dummy initialize
NLST1 = 0 ! dummy initialize

if ((NROW == 0) .and. (ICASE <= 11)) return

select case (ICASE)
  ! -----------------------------------------------
  case (1)
    ! Case A
    ! D(I,J) := Add contraction -VEC2(MU,I)*VEC1(MU,J):
    NI = NISH(ISYM)
    call DGEMM_('T','N',NI,NI,NROW,-One,VEC2,NROW,VEC1,NROW,One,DPT2(IOFDIJ(ISYM)+1),NORB(ISYM))
    ! -----------------------------------------------
  case (2,3)
    ! Case BP
    ! Case BM
    ! Unfold VEC1 and VEC2 into X1(MU,K,I), X2(MU,K,I):
    NX = NROW*NIMX**2
    call mma_allocate(X1,NX,LABEL='X1')
    call mma_allocate(X2,NX,LABEL='X2')
    do ISYMK=1,NSYM
      ISYMI = Mul(ISYMK,ISYM)
      NK = NISH(ISYMK)
      NI = NISH(ISYMI)
      NKI = NK*NI
      if (NKI == 0) cycle
      X1(1:NROW*NKI) = Zero
      X2(1:NROW*NKI) = Zero
      if (ICASE == 2) then
        LLST1 = LLIST(ISYMK,ISYM,14)
        NLST1 = NLIST(ISYMK,ISYM,14)
        VAL1(1) = One
        VAL1(2) = SQR2
      else if (ICASE == 3) then
        LLST1 = LLIST(ISYMK,ISYM,15)
        NLST1 = NLIST(ISYMK,ISYM,15)
        VAL1(1) = One
        VAL1(2) = -One
      end if
      if (NLST1 == 0) cycle
      INCX1 = 1
      INCX2 = NROW
      INCX3 = NROW*NK
      INCY1 = 1
      INCY2 = NROW
      LEN1 = NROW
      call MLTUNF(LIST(LLST1),NLST1,X1,nX,VEC1,size(VEC1,kind=iwp))
      call MLTUNF(LIST(LLST1),NLST1,X2,nX,VEC2,size(VEC2,kind=iwp))
      ! D(I,J) := Add contraction -X2(MU,K,I)*X1(MU,K,J):
      IDIJ = 1+IOFDIJ(ISYMI)
      NO = NORB(ISYMI)
      call DGEMM_('T','N',NI,NI,NROW*NK,-One,X2,NROW*NK,X1,NROW*NK,One,DPT2(IDIJ),NO)
    end do
    call mma_deallocate(X1)
    call mma_deallocate(X2)
    ! -----------------------------------------------
  case (4)
    ! Case C
    ! D(A,B) := Add contraction VEC1(MU,A)*VEC2(MU,B):
    NS = NSSH(ISYM)
    call DGEMM_('T','N',NS,NS,NROW,One,VEC1,NROW,VEC2,NROW,One,DPT2(IOFDAB(ISYM)+1),NORB(ISYM))
    ! -----------------------------------------------
  case (5)
    ! Case D
    IYOFF = 0
    do ISYMA=1,NSYM
      NS = NSSH(ISYMA)
      ISYMI = Mul(ISYMA,ISYM)
      NI = NISH(ISYMI)
      if (NROW*NI*NS == 0) cycle
      ! D(A,B) := Add contraction VEC1(MU,I,A)*VEC2(MU,I,B):
      call DGEMM_('T','N',NS,NS,NROW*NI,One,VEC1(IYOFF+1),NROW*NI,VEC2(IYOFF+1),NROW*NI,One,DPT2(IOFDAB(ISYMA)+1),NORB(ISYMA))
      ! D(I,J) := Add contraction -VEC2(MU,I,A)*VEC1(MU,J,A):
      do IA=1,NS
        IY = 1+IYOFF+NROW*NI*(IA-1)
        call DGEMM_('T','N',NI,NI,NROW,-One,VEC2(IY),NROW,VEC1(IY),NROW,One,DPT2(IOFDIJ(ISYMI)+1),NORB(ISYMI))
      end do
      IYOFF = IYOFF+NROW*NI*NS
    end do
    ! -----------------------------------------------
  case (6,7)
    ! Case EP
    ! Case EM
    NX = NROW*NSMX*NIMX**2
    call mma_allocate(X1,NX,LABEL='X1')
    call mma_allocate(X2,NX,LABEL='X2')
    IYOFF = 0
    do ISYMA=1,NSYM
      ISYMKI = Mul(ISYMA,ISYM)
      NA = NSSH(ISYMA)
      NOA = NORB(ISYMA)
      NKIY = 0
      if (ICASE == 6) NKIY = NIGEJ(ISYMKI)
      if (ICASE == 7) NKIY = NIGTJ(ISYMKI)
      IY = 1+IYOFF
      ! First, contributions to DIJ.
      ! Unfold VEC1 and VEC2 into X1(MU,A;K,I), X2(MU,A;K,I):
      do ISYMK=1,NSYM
        ISYMI = Mul(ISYMK,ISYMKI)
        NK = NISH(ISYMK)
        NI = NISH(ISYMI)
        NAKI = NA*NK*NI
        if (NROW*NAKI == 0) cycle
        X1(1:NROW*NAKI) = Zero
        X2(1:NROW*NAKI) = Zero
        if (ICASE == 6) then
          LLST1 = LLIST(ISYMK,ISYMKI,14)
          NLST1 = NLIST(ISYMK,ISYMKI,14)
          VAL1(1) = One
          VAL1(2) = SQR2
        else if (ICASE == 7) then
          LLST1 = LLIST(ISYMK,ISYMKI,15)
          NLST1 = NLIST(ISYMK,ISYMKI,15)
          VAL1(1) = One
          VAL1(2) = -One
        end if
        if (NLST1 == 0) cycle
        INCX1 = 1
        INCX2 = NROW*NA
        INCX3 = NROW*NA*NK
        INCY1 = 1
        INCY2 = NROW*NA
        LEN1 = NROW*NA
        call MLTUNF(LIST(LLST1),NLST1,X1,nX,VEC1(IY),size(VEC1,kind=iwp)-IY+1)
        call MLTUNF(LIST(LLST1),NLST1,X2,nX,VEC2(IY),size(VEC2,kind=iwp)-IY+1)
        ! D(I,J) := Add contraction -X2(MU,A,K,I)*X1(MU,A,K,J):
        IDIJ = 1+IOFDIJ(ISYMI)
        NOI = NORB(ISYMI)
        call DGEMM_('T','N',NI,NI,NROW*NA*NK,-One,X2,NROW*NA*NK,X1,NROW*NA*NK,One,DPT2(IDIJ),NOI)
      end do
      ! Second, contributions to DAB.
      if (NROW*NA*NKIY == 0) cycle
      do IPAIR=1,NKIY
        IY = 1+IYOFF+NROW*NA*(IPAIR-1)
        call DGEMM_('T','N',NA,NA,NROW,One,VEC1(IY),NROW,VEC2(IY),NROW,One,DPT2(IOFDAB(ISYMA)+1),NOA)
      end do
      IYOFF = IYOFF+NROW*NA*NKIY
    end do
    call mma_deallocate(X1)
    call mma_deallocate(X2)
    ! -----------------------------------------------
  case (8,9)
    ! Case FP
    ! Case FM
    ! Unfold VEC1 and VEC2 into X1(MU,C,A), X2(MU,C,B):
    NX = NROW*NSMX**2
    call mma_allocate(X1,NX,LABEL='X1')
    call mma_allocate(X2,NX,LABEL='X2')
    do ISYMC=1,NSYM
      ISYMA = Mul(ISYMC,ISYM)
      NC = NSSH(ISYMC)
      NA = NSSH(ISYMA)
      NCA = NC*NA
      if (NCA == 0) cycle
      X1(1:NROW*NCA) = Zero
      X2(1:NROW*NCA) = Zero
      if (ICASE == 8) then
        LLST1 = LLIST(ISYMC,ISYM,16)
        NLST1 = NLIST(ISYMC,ISYM,16)
        VAL1(1) = One
        VAL1(2) = SQR2
      else if (ICASE == 9) then
        LLST1 = LLIST(ISYMC,ISYM,17)
        NLST1 = NLIST(ISYMC,ISYM,17)
        VAL1(1) = One
        VAL1(2) = -One
      end if
      if (NLST1 == 0) cycle
      INCX1 = 1
      INCX2 = NROW
      INCX3 = NROW*NC
      INCY1 = 1
      INCY2 = NROW
      LEN1 = NROW
      call MLTUNF(LIST(LLST1),NLST1,X1,nX,VEC1,size(VEC1,kind=iwp))
      call MLTUNF(LIST(LLST1),NLST1,X2,nX,VEC2,size(VEC2,kind=iwp))
      ! D(A,B) := Add contraction  X1(MU,C,A)*X2(MU,C,B):
      IDAB = 1+IOFDAB(ISYMA)
      NOA = NORB(ISYMA)
      call DGEMM_('T','N',NA,NA,NROW*NC,+One,X1,NROW*NC,X2,NROW*NC,One,DPT2(IDAB),NOA)
    end do
    call mma_deallocate(X1)
    call mma_deallocate(X2)
    ! -----------------------------------------------
  case (10,11)
    ! Case GP
    ! Case GM
    NX = NROW*NIMX*NSMX**2
    call mma_allocate(X1,NX,LABEL='X1')
    call mma_allocate(X2,NX,LABEL='X2')
    IYOFF = 0
    do ISYMI=1,NSYM
      ISYMCA = Mul(ISYMI,ISYM)
      NI = NISH(ISYMI)
      NOI = NORB(ISYMI)
      NCAY = 0
      if (ICASE == 10) NCAY = NAGEB(ISYMCA)
      if (ICASE == 11) NCAY = NAGTB(ISYMCA)
      IY = 1+IYOFF
      ! First, contributions to DAB.
      ! Unfold VEC1 and VEC2 into X1(MU,I;C,A), X2(MU,I;C,A):
      do ISYMC=1,NSYM
        ISYMA = Mul(ISYMC,ISYMCA)
        NC = NSSH(ISYMC)
        NA = NSSH(ISYMA)
        NICA = NI*NC*NA
        if (NROW*NICA == 0) cycle
        X1(1:NROW*NICA) = Zero
        X2(1:NROW*NICA) = Zero
        if (ICASE == 10) then
          LLST1 = LLIST(ISYMC,ISYMCA,16)
          NLST1 = NLIST(ISYMC,ISYMCA,16)
          VAL1(1) = One
          VAL1(2) = SQR2
        else if (ICASE == 11) then
          LLST1 = LLIST(ISYMC,ISYMCA,17)
          NLST1 = NLIST(ISYMC,ISYMCA,17)
          VAL1(1) = One
          VAL1(2) = -One
        end if
        if (NLST1 == 0) cycle
        INCX1 = 1
        INCX2 = NROW*NI
        INCX3 = NROW*NI*NC
        INCY1 = 1
        INCY2 = NROW*NI
        LEN1 = NROW*NI
        call MLTUNF(LIST(LLST1),NLST1,X1,nX,VEC1(IY),size(VEC1,kind=iwp)-IY+1)
        call MLTUNF(LIST(LLST1),NLST1,X2,nX,VEC2(IY),size(VEC2,kind=iwp)-IY+1)
        ! D(A,B) := Add contraction +X1(MU,I,C,A)*X2(MU,I,C,B):
        IDAB = 1+IOFDAB(ISYMA)
        NOA = NORB(ISYMA)
        call DGEMM_('T','N',NA,NA,NROW*NI*NC,+One,X1,NROW*NI*NC,X2,NROW*NI*NC,One,DPT2(IDAB),NOA)
      end do
      ! Second, contributions to DIJ.
      if (NROW*NI*NCAY == 0) cycle
      do IPAIR=1,NCAY
        IY = 1+IYOFF+NROW*NI*(IPAIR-1)
        call DGEMM_('T','N',NI,NI,NROW,-One,VEC2(IY),NROW,VEC1(IY),NROW,One,DPT2(IOFDIJ(ISYMI)+1),NOI)
      end do
      IYOFF = IYOFF+NROW*NI*NCAY
    end do
    call mma_deallocate(X1)
    call mma_deallocate(X2)
    ! -----------------------------------------------
  case (12,13)
    ! Case HP
    ! Case HM
    ! The unfolded arrays are kept small (not 2 x NROW x NIMX**2 and 2 x NCOL x NSMX**2, each about twice a whole block):
    ! the inactive part unfolds one inactive index K at a time, the virtual part a batch of columns at a time. The
    ! contractions are done per K and per column (IJ) in a fixed order, so the result does not depend on the batch size.
    if (NROW > 0) then
      ! Unfold VEC1 and VEC2 into X1(MU,I), X2(MU,I) for one K at a time (= X(MU,K,I) of the full unfold):
      NX = NROW*NIMX
      call mma_allocate(X1,NX,LABEL='X1')
      call mma_allocate(X2,NX,LABEL='X2')
      do ISYMK=1,NSYM
        ISYMI = Mul(ISYMK,ISYM)
        NK = NISH(ISYMK)
        NI = NISH(ISYMI)
        if (NK*NI == 0) cycle
        if (ICASE == 12) then
          LLST1 = LLIST(ISYMK,ISYM,14)
          NLST = NLIST(ISYMK,ISYM,14)
          VAL1(1) = One
          VAL1(2) = SQR2
        else
          LLST1 = LLIST(ISYMK,ISYM,15)
          NLST = NLIST(ISYMK,ISYM,15)
          VAL1(1) = One
          VAL1(2) = -One
        end if
        if (NLST == 0) cycle
        INCX1 = 1
        INCX2 = 0
        INCX3 = NROW
        INCY1 = 1
        INCY2 = NROW
        LEN1 = NROW
        IDIJ = 1+IOFDIJ(ISYMI)
        NO = NORB(ISYMI)
        ! The list entries (K,I,KI) come ordered by K: take those of one K at a time
        ILST = 1
        do while (ILST <= NLST)
          K = LIST(LLST1+4*(ILST-1))
          NLST1 = 1
          do while (ILST+NLST1 <= NLST)
            if (LIST(LLST1+4*(ILST+NLST1-1)) /= K) exit
            NLST1 = NLST1+1
          end do
          X1(1:NROW*NI) = Zero
          X2(1:NROW*NI) = Zero
          LLSTK = LLST1+4*(ILST-1)
          call MLTUNF(LIST(LLSTK),NLST1,X1,nX,VEC1,size(VEC1,kind=iwp))
          call MLTUNF(LIST(LLSTK),NLST1,X2,nX,VEC2,size(VEC2,kind=iwp))
          ! D(I,J) := Add contraction -X2(MU,I)*X1(MU,J) for this K:
          call DGEMM_('T','N',NI,NI,NROW,-One,X2,NROW,X1,NROW,One,DPT2(IDIJ),NO)
          ILST = ILST+NLST1
        end do
      end do
      call mma_deallocate(X1)
      call mma_deallocate(X2)
    end if
    if (NCOL > 0) then
      ! Unfold COL1 and COL2 into X1(A,C,IJ), X2(A,C,IJ) for a batch of columns IJ at a time:
      NCAMX = 0
      do ISYMC=1,NSYM
        NCAMX = max(NCAMX,NSSH(ISYMC)*NSSH(Mul(ISYMC,ISYM)))
      end do
      ! Batch size: each array at most MxUnfold reals and at most half a block (and at least one column)
      NB = max(1,min(NCOL,min(MxUnfold,(NIN*NCOL)/2)/max(1,NCAMX)))
      NX = NCAMX*NB
      call mma_allocate(X1,NX,LABEL='X1')
      call mma_allocate(X2,NX,LABEL='X2')
      do ISYMC=1,NSYM
        ISYMA = Mul(ISYMC,ISYM)
        NC = NSSH(ISYMC)
        NA = NSSH(ISYMA)
        NCA = NC*NA
        if (NCA == 0) cycle
        if (ICASE == 12) then
          LLST1 = LLIST(ISYMA,ISYM,16)
          NLST1 = NLIST(ISYMA,ISYM,16)
          VAL1(1) = One
          VAL1(2) = SQR2
        else
          LLST1 = LLIST(ISYMA,ISYM,17)
          NLST1 = NLIST(ISYMA,ISYM,17)
          VAL1(1) = One
          VAL1(2) = -One
        end if
        if (NLST1 == 0) cycle
        INCX1 = NCA
        INCX2 = 1
        INCX3 = NA
        INCY1 = NIN
        INCY2 = 1
        IDAB = 1+IOFDAB(ISYMA)
        NOA = NORB(ISYMA)
        do JSTA=1,NCOL,NB
          JEND = min(JSTA+NB-1,NCOL)
          LEN1 = JEND-JSTA+1
          X1(1:NCA*LEN1) = Zero
          X2(1:NCA*LEN1) = Zero
          IY = 1+NIN*(JSTA-1)
          call MLTUNF(LIST(LLST1),NLST1,X1,nX,COL1(IY:),size(COL1(IY:),kind=iwp))
          call MLTUNF(LIST(LLST1),NLST1,X2,nX,COL2(IY:),size(COL2(IY:),kind=iwp))
          ! D(A,B) := Add contraction X1(A,C,IJ)*X2(B,C,IJ), one column IJ at a time:
          do IJ=1,LEN1
            IX = 1+NCA*(IJ-1)
            call DGEMM_('N','T',NA,NA,NC,One,X1(IX),NA,X2(IX),NA,One,DPT2(IDAB),NOA)
          end do
        end do
      end do
      call mma_deallocate(X1)
      call mma_deallocate(X2)
    end if
  case default
    call ABEND()
end select

contains

subroutine MLTUNF(LST,nLST,X,nX,Y,nY)
  ! Given a list with entries LST(4,ITEM), ITEM=1,NLST,
  ! with entries called L1,L2,L3,L4 for given ITEM, and
  ! an array of the form Y(p,q), compute the matrix
  !    X(p,L1,L2) := Add V*Y(p,L3), p=1..LEN1
  ! where V=VAL1(L4), looped over ITEM=1,NLST.
  ! Note: Arrays are addressed by strides given in common.

  integer(kind=iwp), intent(in) :: nLST, LST(4,nLST), nX, nY
  real(kind=wp), intent(inout) :: X(nX)
  real(kind=wp), intent(in) :: Y(nY)
  integer(kind=iwp) :: ILST, IX, IY, L1, L2, L3, L4
  real(kind=wp) :: V

  do ILST=1,NLST
    L1 = LST(1,ILST)
    L2 = LST(2,ILST)
    L3 = LST(3,ILST)
    L4 = LST(4,ILST)
    V = VAL1(L4)
    IX = 1+INCX2*(L1-1)+INCX3*(L2-1)
    IY = 1+INCY2*(L3-1)
    call DAXPY_(LEN1,V,Y(IY),INCY1,X(IX),INCX1)
  end do

end subroutine MLTUNF

end subroutine DIADNS
