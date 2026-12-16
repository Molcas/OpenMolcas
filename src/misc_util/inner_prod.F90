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
!  inner_prod
!
!> @brief
!>   Calculate the inner product of a single structure.
!> @author Ignacio Fdez. Galv&aacute;n
!>
!> @details
!> Returns the inner product of the weighted coordinates of a single structure:
!>  \f[P = \sum_{i=1,N} w_i ( x_i^2 + y_i^2 + z_i^2 ) \f]
!>
!> @param[in] x   Cartesian coordinates of the structure
!> @param[in] w   Weights for each atom
!> @param[in] nAt Number of atoms in the structures
!>
!> @return The inner product \f$ P \f$
!***********************************************************************

function inner_prod(x,w,nAt)

use Constants, only: Zero
use Definitions, only: wp, iwp

implicit none
real(kind=wp) :: inner_prod
integer(kind=iwp), intent(in) :: nAt
real(kind=wp), intent(in) :: x(3,nAt), w(nAt)
integer(kind=iwp) :: iAt
real(kind=wp) :: r

r = Zero
do iAt=1,nAt
  r = r+w(iAt)*(x(1,iAt)**2+x(2,iAt)**2+x(3,iAt)**2)
end do
inner_prod = r

end function inner_prod
