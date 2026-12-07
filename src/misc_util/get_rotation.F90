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
! Copyright (C) 2013,2014, Ignacio Fdez. Galvan                        *
!***********************************************************************
!> @name Internal
!>
!> These procedures are probably not very useful outside the file.
!> @{
!***********************************************************************
!  get_rotation
!
!> @brief
!>   Compute the RMSD and superpose two structures.
!> @author Ignacio Fdez. Galv&aacute;n
!>
!> @details
!> Calculate the minimum weighted RMSD between two structures and, optionally,
!> rotate and translate the first one to be superposed onto the other.
!>
!> @param[in,out] x      Cartesian coordinates of the first structure
!> @param[in]     y      Cartesian coordinates of the second structure
!> @param[in]     w      Weights for each atom
!> @param[in]     nAt    Number of atoms in the structures
!> @param[out]    RMSD   Minimum weighted RMSD between the two final structures
!> @param[in]     rotate Flag for changing the coordinates or not
!***********************************************************************

subroutine get_rotation(x,y,w,nAt,RMSD,rotate)

use BLAS_wrappers, only: ddot_
use LAPACK_wrappers, only: dsyev_
use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Two
! if USE_QCD is defined, use the real QCD method, otherwise use conventional
! method to locate the largest eigenvalue (may be more robust in some cases)
!#define USE_QCD
#ifdef USE_QCD
use Constants, only: Half
#endif
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: nAt
real(kind=wp), intent(inout) :: x(3,nAt)
real(kind=wp), intent(in) :: y(3,nAt), w(nAt)
real(kind=wp), intent(out) :: RMSD
logical(kind=iwp), intent(in) :: rotate
integer(kind=iwp) :: i, iAt
real(kind=wp) :: c_x(3), c_y(3), Gx, Gy, Kxy(4,4), lambda, Mxy(3,3), q(4), wTot
#ifdef USE_QCD
real(kind=wp) :: Poly(5)
#else
real(kind=wp) :: wTmp(100)
#endif
real(kind=wp), allocatable :: xCen(:,:), yCen(:,:)
real(kind=wp), external :: inner_prod

call mma_allocate(xCen,3,nAt)
call mma_allocate(yCen,3,nAt)
! Center the two structures and calculate their inner products
call center_mol(x,w,nAt,c_x,xCen)
call center_mol(y,w,nAt,c_y,yCen)
Gx = inner_prod(xCen,w,nAt)
Gy = inner_prod(yCen,w,nAt)
call inner_mat(xCen,yCen,w,nAt,Mxy)
! Find the largest eigenvalue (always lower or equal to (Gx+Gy)/2)
#ifdef USE_QCD
call build_polynomial(Mxy,Poly)
lambda = Half*(Gx+Gy)
call find_lambda(Poly,lambda)
#else
call build_K_matrix(Mxy,Kxy)
i = 0
call dsyev_('N','U',4,Kxy,4,q,wTmp,100,i)
lambda = q(4)
#endif
! Calculate the optimized RMSD value
wTot = sum(w)
RMSD = sqrt(abs(Gx+Gy-Two*lambda)/wTot)
! The rotation is only performed if an actual superposition is requested
if (rotate) then
  ! The rotation quaternion is obtained as the eigenvector of K corresponding
  ! to the eigenvalue lambda.
  call build_K_matrix(Mxy,Kxy)
  call get_eigenvector(Kxy,lambda,q)
  ! Apply the rotation to the first structure. Before rotation, the quaternion
  ! must be normalized and the rotation inverted (change of sign in the 1st component)
  q(:) = q(:)/sqrt(DDot_(4,q,1,q,1))
  q(1) = -q(1)
  call apply_rotation(xCen,nAt,q)
  ! Translate the structure to match the second (reference) one
  do iAt=1,nAt
    xCen(:,iAt) = xCen(:,iAt)+c_y(:)
  end do
  ! Copy the aligned structures back in the original matrices
  x(:,:) = xCen(:,:)
end if
call mma_deallocate(xCen)
call mma_deallocate(yCen)

end subroutine get_rotation
