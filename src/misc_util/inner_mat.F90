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
!  inner_mat
!
!> @brief
!>   Calculate the inner product matrix of two structures.
!> @author Ignacio Fdez. Galv&aacute;n
!>
!> @details
!> Calculate the inner product matrix of the weighted coordinates of two structures,
!> \f$ A, B \f$:
!>   \f[ M_{ij} = \sum_{k=1,N} w_i (A_i)_k (B_j)_k \quad i,j \in \{x, y, z\} \f]
!>
!> @param[in]  x   Cartesian coordinates of the first structure
!> @param[in]  y   Cartesian coordinates of the second structure
!> @param[in]  w   Weights for each atom
!> @param[in]  nAt Number of atoms in the structures
!> @param[out] M   Inner product matrix
!***********************************************************************

subroutine inner_mat(x,y,w,nAt,M)

use Constants, only: Zero
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: nAt
real(kind=wp), intent(in) :: x(3,nAt), y(3,nAt), w(nAt)
real(kind=wp), intent(out) :: M(3,3)
integer(kind=iwp) :: i, iAt

M(:,:) = Zero
do iAt=1,nAt
  do i=1,3
    M(:,i) = M(:,i)+w(iAt)*x(:,iAt)*y(i,iAt)
  end do
end do

end subroutine inner_mat
