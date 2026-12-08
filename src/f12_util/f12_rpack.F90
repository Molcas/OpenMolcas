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
! Pair-symmetric storage of a geminal block R(i,P,j,Q) (i, j internal,
! 1..nI; P, Q in the pair space 1..nP) with R(i,P,j,Q) = R(j,Q,i,P)
! (electron exchange, symmetric operators: f12 and 1/r12 blocks).
! Seen as a matrix over the composite index (i,P) the block is symmetric;
! only the lower block triangle P >= Q is kept, as column panels:
!   panel Q = Pk(off(Q)+1 : off(Q)+nr(Q)*nI), an nr(Q) x nI matrix with
!   rows (i,P), P = Q..nP (i fastest), nr(Q) = nI (nP-Q+1), columns j;
! memory nI^2 nP (nP+1)/2 instead of nI^2 nP^2. An nI x nI block
! R(:,P,:,Q) is stored (P >= Q) or the transpose of a stored one (P < Q).

module F12_RPack

use Index_Functions, only: nTri_Elem
use BLAS_wrappers, only: dgemm_
use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Zero, One
use Definitions, only: wp, iwp

implicit none
private

! packed pair-symmetric block (layout: see the file header and RP_Off/RP_Nr)
type RPk_Type
  ! internal orbitals (i, j) and P/Q range (OBS + CABS)
  integer(kind=iwp) :: nI = 0, nP = 0
  ! the panels Q = 1..nP one after the other, RP_Size(nI,nP) elements
  real(kind=wp), allocatable :: Pk(:)
end type RPk_Type

public :: RP_Alloc, RP_Col, RP_Copy, RP_Free, RP_FromFull, RP_Get_Blk, RP_Mask13, RP_Move, RP_Nr, RP_Off, RP_Rot13, RP_RotNO, &
          RP_Size, RPk_Type

contains

! allocate B for nI internal orbitals and nP functions P, zeroed (releases
! the old contents; Label: mma label)
subroutine RP_Alloc(B,nI,nP,Label)
  type(RPk_Type), intent(inout) :: B
  integer(kind=iwp), intent(in) :: nI, nP
  character(len=*), intent(in) :: Label
  call RP_Free(B)
  B%nI = nI
  B%nP = nP
  call mma_allocate(B%Pk,max(RP_Size(nI,nP),1),label=Label)
  B%Pk(:) = Zero
end subroutine RP_Alloc

! release B (empty, nI = nP = 0)
subroutine RP_Free(B)
  type(RPk_Type), intent(inout) :: B
  if (allocated(B%Pk)) call mma_deallocate(B%Pk)
  B%nI = 0
  B%nP = 0
end subroutine RP_Free

! move A into B (no copy), A empty afterwards
subroutine RP_Move(A,B)
  type(RPk_Type), intent(inout) :: A, B
  call RP_Free(B)
  B%nI = A%nI
  B%nP = A%nP
  call move_alloc(A%Pk,B%Pk)
  A%nI = 0
  A%nP = 0
end subroutine RP_Move

! B = copy of A (allocated with mma label Label)
subroutine RP_Copy(A,B,Label)
  type(RPk_Type), intent(in) :: A
  type(RPk_Type), intent(inout) :: B
  character(len=*), intent(in) :: Label
  call RP_Alloc(B,A%nI,A%nP,Label)
  B%Pk(:) = A%Pk(:)
end subroutine RP_Copy

! number of stored elements nI^2 nP (nP+1)/2
function RP_Size(nI,nP) result(n)
  integer(kind=iwp) :: n
  integer(kind=iwp), intent(in) :: nI, nP
  n = nI*nI*nTri_Elem(nP)
end function RP_Size

! offset (0-based) of panel Q
function RP_Off(B,Q) result(o)
  integer(kind=iwp) :: o
  type(RPk_Type), intent(in) :: B
  integer(kind=iwp), intent(in) :: Q
  o = B%nI*B%nI*((Q-1)*B%nP-nTri_Elem(Q-2))
end function RP_Off

! number of rows of panel Q
function RP_Nr(B,Q) result(n)
  integer(kind=iwp) :: n
  type(RPk_Type), intent(in) :: B
  integer(kind=iwp), intent(in) :: Q
  n = B%nI*(B%nP-Q+1)
end function RP_Nr

! X(i,j) = R(i,P,j,Q)
subroutine RP_Get_Blk(B,P,Q,X)
  type(RPk_Type), intent(in) :: B
  integer(kind=iwp), intent(in) :: P, Q
  real(kind=wp), intent(out) :: X(B%nI,B%nI)
  integer(kind=iwp) :: i, j, k0, nI, nr
  nI = B%nI
  if (P >= Q) then
    nr = RP_Nr(B,Q)
    k0 = RP_Off(B,Q)+nI*(P-Q)
    do j=1,nI
      X(:,j) = B%Pk(k0+1+nr*(j-1):k0+nI+nr*(j-1))
    end do
  else
    ! R(i,P,j,Q) = R(j,Q,i,P), stored in panel P
    nr = RP_Nr(B,P)
    k0 = RP_Off(B,P)+nI*(Q-P)
    do i=1,nI
      X(i,:) = B%Pk(k0+1+nr*(i-1):k0+nI+nr*(i-1))
    end do
  end if
end subroutine RP_Get_Blk

! X(i,P,j) = R(i,P,j,Q) for P = P0..P1 (default all); X(nI,P1-P0+1,nI)
subroutine RP_Col(B,Q,X,P0,P1)
  type(RPk_Type), intent(in) :: B
  integer(kind=iwp), intent(in) :: Q
  real(kind=wp), intent(out) :: X(:,:,:)
  integer(kind=iwp), intent(in), optional :: P0, P1
  integer(kind=iwp) :: i, j, k0, nI, nr, P, Pa, Pb
  nI = B%nI
  Pa = 1
  Pb = B%nP
  if (present(P0)) Pa = P0
  if (present(P1)) Pb = P1
  if (Pb < Pa) return
  if ((size(X,1,kind=iwp) /= nI) .or. (size(X,2,kind=iwp) /= Pb-Pa+1) .or. (size(X,3,kind=iwp) /= nI)) &
    call SysAbendMsg('RP_Col','X has the wrong shape','expected (nI,P1-P0+1,nI)')
  ! P >= Q: rows of panel Q (contiguous nI segments)
  nr = RP_Nr(B,Q)
  do j=1,nI
    do P=max(Pa,Q),Pb
      k0 = RP_Off(B,Q)+nI*(P-Q)+nr*(j-1)
      X(:,P-Pa+1,j) = B%Pk(k0+1:k0+nI)
    end do
  end do
  ! P < Q: R(i,P,j,Q) = R(j,Q,i,P), row block Q of panel P
  do P=Pa,min(Pb,Q-1)
    nr = RP_Nr(B,P)
    k0 = RP_Off(B,P)+nI*(Q-P)
    do i=1,nI
      do j=1,nI
        X(i,P-Pa+1,j) = B%Pk(k0+j+nr*(i-1))
      end do
    end do
  end do
end subroutine RP_Col

! store panel Q of B from the full slab A(i,P,j) = R(i,P,j,Q) (rows P >= Q)
subroutine Pack_Q(B,A,Q)
  type(RPk_Type), intent(inout) :: B
  real(kind=wp), intent(in) :: A(B%nI,B%nP,B%nI)
  integer(kind=iwp), intent(in) :: Q
  integer(kind=iwp) :: j, k0, nI, nr, P
  nI = B%nI
  nr = RP_Nr(B,Q)
  k0 = RP_Off(B,Q)
  do j=1,nI
    do P=Q,B%nP
      B%Pk(k0+nI*(P-Q)+nr*(j-1)+1:k0+nI*(P-Q+1)+nr*(j-1)) = A(:,P,j)
    end do
  end do
end subroutine Pack_Q

! pack a full block A(nI,nP,nI,nP) (the lower block triangle is taken)
subroutine RP_FromFull(A,nI,nP,B,Label)
  integer(kind=iwp), intent(in) :: nI, nP
  real(kind=wp), intent(in) :: A(nI,nP,nI,nP)
  type(RPk_Type), intent(inout) :: B
  character(len=*), intent(in) :: Label
  integer(kind=iwp) :: Q
  call RP_Alloc(B,nI,nP,Label)
  ! thread safe: Pack_Q(Q) writes only the panel Q of B%Pk (disjoint ranges)
!$omp parallel do default(none) shared(A,B,nP) private(Q) schedule(dynamic)
  do Q=1,nP
    call Pack_Q(B,A(:,:,:,Q),Q)
  end do
!$omp end parallel do
end subroutine RP_FromFull

! rotate indices 1 and 3 (i, j) of every block with the panels Q0..Q1:
! R(i',P,j',Q) = sum_ij U(i,i') U(j,j') R(i,P,j,Q)
subroutine RP_Rot13(B,U,Q0,Q1)
  type(RPk_Type), intent(inout) :: B
  real(kind=wp), intent(in) :: U(B%nI,B%nI)
  integer(kind=iwp), intent(in) :: Q0, Q1
  integer(kind=iwp) :: k0, nI, nr, Q
  real(kind=wp), allocatable :: Tm(:)
  nI = B%nI
  if ((nI == 0) .or. (Q1 < Q0)) return
  call mma_allocate(Tm,RP_Nr(B,Q0)*nI,label='RotTm')
  do Q=Q0,Q1
    nr = RP_Nr(B,Q)
    k0 = RP_Off(B,Q)
    ! columns j: Tm(nr,nI) = panel U
    call dgemm_('N','N',nr,nI,nI,One,B%Pk(k0+1),nr,U,nI,Zero,Tm,nr)
    ! rows i: the panel as an nI x nr matrix (columns (P,j)): U^T Tm
    call dgemm_('T','N',nI,nr,nI,One,U,nI,Tm,nI,Zero,B%Pk(k0+1),nI)
  end do
  call mma_deallocate(Tm)
end subroutine RP_Rot13

! natural-orbital rotation: indices 1, 3 (all blocks) and the first nI
! entries of indices 2, 4 (internal part of the pair space) with U(nI,nI)
subroutine RP_RotNO(B,U)
  type(RPk_Type), intent(inout) :: B
  real(kind=wp), intent(in) :: U(B%nI,B%nI)
  integer(kind=iwp) :: j, k, nI, nP, Q
  real(kind=wp), allocatable :: Tm(:,:,:,:), Wk(:,:)
  nI = B%nI
  nP = B%nP
  if (nI == 0) return
  ! every element with P <= nI or Q <= nI lives in the panels 1..nI:
  ! unpack R(:,:,:,1:nI), rotate all four indices, repack
  call mma_allocate(Tm,nI,nP,nI,nI,label='RotNO')
  do Q=1,nI
    call RP_Col(B,Q,Tm(:,:,:,Q))
  end do
  ! index 4 (Q = 1..nI)
  call mma_allocate(Wk,nI*nP*nI,nI,label='RotNOw')
  call dgemm_('N','N',nI*nP*nI,nI,nI,One,Tm,nI*nP*nI,U,nI,Zero,Wk,nI*nP*nI)
  Tm(:,:,:,:) = reshape(Wk,[nI,nP,nI,nI])
  call mma_deallocate(Wk)
  ! index 2 (P = 1..nI), index 1, index 3
  do k=1,nI
    do j=1,nI
      call Rot_Left(Tm(:,:,j,k))
    end do
  end do
  call mma_allocate(Wk,nI*nP,nI,label='RotNOw')
  do k=1,nI
    call dgemm_('N','N',nI*nP,nI,nI,One,Tm(1,1,1,k),nI*nP,U,nI,Zero,Wk,nI*nP)
    Tm(:,:,:,k) = reshape(Wk,[nI,nP,nI])
  end do
  call mma_deallocate(Wk)
  call mma_allocate(Wk,nI,nP*nI*nI,label='RotNOw')
  call dgemm_('T','N',nI,nP*nI*nI,nI,One,U,nI,Tm,nI,Zero,Wk,nI)
  Tm(:,:,:,:) = reshape(Wk,[nI,nP,nI,nI])
  call mma_deallocate(Wk)
  do Q=1,nI
    call Pack_Q(B,Tm(:,:,:,Q),Q)
  end do
  call mma_deallocate(Tm)
  ! the other panels: indices 1, 3 only
  if (nP > nI) call RP_Rot13(B,U,nI+1,nP)

  contains

  ! X(:,1:nI) <- X(:,1:nI) U (index 2 of an (i,P) slab)
  subroutine Rot_Left(X)
    real(kind=wp), intent(inout) :: X(nI,nP)
    real(kind=wp) :: Y(nI,nI)
    Y(:,:) = X(:,1:nI)
    call dgemm_('N','N',nI,nI,nI,One,Y,nI,U,nI,Zero,X,nI)
  end subroutine Rot_Left

end subroutine RP_RotNO

! zero the elements with i or j not kept
subroutine RP_Mask13(B,Keep)
  type(RPk_Type), intent(inout) :: B
  logical(kind=iwp), intent(in) :: Keep(B%nI)
  integer(kind=iwp) :: i, j, k0, nI, nr, Q
  nI = B%nI
  if (all(Keep)) return
!$omp parallel do private(Q,j,k0,nr,i) schedule(dynamic)
  do Q=1,B%nP
    nr = RP_Nr(B,Q)
    k0 = RP_Off(B,Q)
    do j=1,nI
      if (.not. Keep(j)) then
        B%Pk(k0+1+nr*(j-1):k0+nr*j) = Zero
      else
        do i=1,nI
          if (.not. Keep(i)) B%Pk(k0+nr*(j-1)+i:k0+nr*j:nI) = Zero
        end do
      end if
    end do
  end do
!$omp end parallel do
end subroutine RP_Mask13

end module F12_RPack
