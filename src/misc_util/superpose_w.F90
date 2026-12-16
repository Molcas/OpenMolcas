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
!  Superpose_w
!
!> @brief
!>   Superpose two structures.
!> @author Ignacio Fdez. Galv&aacute;n
!>
!> @details
!> Superpose two structures, with weights.
!> The coordinates of the first structure are modified.
!>
!> @param[in,out]  x    Cartesian coordinates of the first structure
!> @param[in]      y    Cartesian coordinates of the second structure
!> @param[in]      w    Weights for each atom
!> @param[in]      nAt  Number of atoms in the structures
!> @param[out]     RMSD Weighted RMSD between the two final structures
!> @param[out]     RMax Maximum atom-wise (weighted) distance between the two structures
!>
!> @see ::Superpose
!***********************************************************************

subroutine Superpose_w(x,y,w,nAt,RMSD,RMax)

use Constants, only: Zero
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: nAt
real(kind=wp), intent(inout) :: x(3,nAt)
real(kind=wp), intent(in) :: y(3,nAt), w(nAt)
real(kind=wp), intent(out) :: RMSD, RMax
integer(kind=iwp) :: iAt
real(kind=wp) :: r2

call get_rotation(x,y,w,nAt,RMSD,.true.)
! Calculate the maximum weighted distance between atoms
! (not sure what meaning it has with w!=1)
RMax = Zero
do iAt=1,nAt
  r2 = (x(1,iAt)-y(1,iAt))**2+(x(2,iAt)-y(2,iAt))**2+(x(3,iAt)-y(3,iAt))**2
  RMax = max(RMax,w(iAt)*r2)
end do
RMax = sqrt(RMax)

end subroutine Superpose_w
