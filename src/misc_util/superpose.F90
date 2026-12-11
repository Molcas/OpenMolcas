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
!> Superpose two structures, with equal weights.
!> The coordinates of the first structure are modified.
!>
!> @param[in,out]  x    Cartesian coordinates of the first structure
!> @param[in]      y    Cartesian coordinates of the second structure
!> @param[in]      nAt  Number of atoms in the structures
!> @param[out]     RMSD RMSD between the two final structures
!> @param[out]     RMax Maximum atom-wise distance between the two structures
!>
!> @see ::Superpose_w
!***********************************************************************

subroutine Superpose(x,y,nAt,RMSD,RMax)

use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: One
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: nAt
real(kind=wp), intent(inout) :: x(3,nAt)
real(kind=wp), intent(in) :: y(3,nAt)
real(kind=wp), intent(out) :: RMSD, RMax
real(kind=wp), allocatable :: w(:)

call mma_allocate(w,nAt)
w(:) = One
call Superpose_w(x,y,w,nAt,RMSD,RMax)
call mma_deallocate(w)

end subroutine Superpose
