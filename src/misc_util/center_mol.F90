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
!  center_mol
!
!> @brief
!>   Center a structure on its weighted geometric center.
!> @author Ignacio Fdez. Galv&aacute;n
!>
!> @details
!> Center a structure on its weighted geometric center.
!>
!> @param[in]  x    Cartesian coordinates of the structure
!> @param[in]  w    Weights for each atom
!> @param[in]  nAt  Number of atoms in the structures
!> @param[out] c    Weighted center
!> @param[out] xCen Centered Cartesian coordinates
!***********************************************************************

subroutine center_mol(x,w,nAt,c,xCen)

use Constants, only: Zero
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: nAt
real(kind=wp), intent(in) :: x(3,nAt), w(nAt)
real(kind=wp), intent(out) :: c(3), xCen(3,nAt)
integer(kind=iwp) :: i, iAt
real(kind=wp) :: wTot

! Compute the total weight
wTot = sum(w)
do i=1,3
  ! Calculate the center in each dimension (x, y, z)
  c(i) = Zero
  do iAt=1,nAt
    c(i) = c(i)+w(iAt)*x(i,iAt)
  end do
  c(i) = c(i)/wTot
  ! Center the structure in each dimension
  xCen(i,:) = x(i,:)-c(i)
end do

end subroutine center_mol
