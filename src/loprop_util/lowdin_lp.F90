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

subroutine Lowdin_LP(S,C,nDim)
! S: full-storage overlap (S) matrix
! C: on exit, the S^-1/2 matrix

use Index_Functions, only: nTri_Elem
use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Zero, One
use Definitions, only: wp, iwp, u6

implicit none
integer(kind=iwp), intent(in) :: nDim
real(kind=wp), intent(in) :: S(nDim,nDim)
real(kind=wp), intent(out) :: C(nDim,nDim)
integer(kind=iwp) :: i, ij, j, k
real(kind=wp) :: eigenv, sij, toosml
real(kind=wp), allocatable :: Blk(:,:), Eval(:)
real(kind=wp), parameter :: DANGER = 1.0e3_wp, DIAGTH = 1.0e-12_wp

! diagth  threshold for matrix diagonalization used in
!         subroutine jacobi.  in jacobi, this  constant
!         is called doneth.
! danger  criterion for deciding that the job should be
!         aborted due to numerical problems caused by near
!         linear dependencies in the basis set.
!         all eigenvalues of the weighted overlap
!         matrix must be greater than DIAGTH*DANGER.

toosml = diagth*danger

call mma_allocate(Eval,nTri_Elem(nDim),label='Eval')
call mma_allocate(Blk,nDim,nDim,label='Blk')
call unitmat(Blk,nDim)
ij = 0
do i=1,nDim
  do j=1,i
    ij = ij+1
    Eval(ij) = S(i,j)
  end do
end do

! diagonalize overlap matrix

call Jacob(Eval,Blk,nDim,nDim)

!call RecPrt('Blk',' ',Blk,nDim,nDim)
!call TriPrt('Eval',' ',Eval,nDim)

! form the inverse sqrt of the overlap matrix of the vectors:
! (avoid numerical problems of linear dependence (too small eigenvalues)
! by prescreening the eigenvalues)

do i=1,nDim
  eigenv = Eval(nTri_Elem(i))
  if (eigenv < toosml) then
    write(u6,910) eigenv,toosmL
    return
  end if
  Eval(nTri_Elem(i)) = One/sqrt(eigenv)
end do

! Compute S^-1/2

do i=1,nDim
  do j=1,i
    sij = Zero
    do k=1,nDim
      sij = sij+Eval(nTri_Elem(k))*Blk(i,k)*Blk(j,k)
    end do
    C(i,j) = sij
    C(j,i) = sij
  end do
end do

call mma_deallocate(Eval)
call mma_deallocate(Blk)

!call RecPrt('C',' ',C,nDim,nDim)

910 format(/1X,'An eigenvalue of the overlap matrix of the symmetrized Jacobi transf. matrix of ',ES13.5,' has been found.'/1X, &
           'This is lower than the allowed threshold of ',ES13.5)

end subroutine Lowdin_LP
