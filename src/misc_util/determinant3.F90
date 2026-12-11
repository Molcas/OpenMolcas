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
!  determinant3
!
!> @brief
!>   Return the determinant of a 3&times;3 matrix.
!> @author Ignacio Fdez. Galv&aacute;n
!>
!> @details
!> Returns the determinant of a 3&times;3 matrix.
!>
!> @param[in] M The matrix
!>
!> @return The determinant of \p M
!***********************************************************************

function determinant3(M)

use Definitions, only: wp

implicit none
real(kind=wp) :: determinant3
real(kind=wp), intent(in) :: M(3,3)

determinant3 = (M(1,1)*M(2,2)*M(3,3)+M(1,2)*M(2,3)*M(3,1)+M(1,3)*M(2,1)*M(3,2))- &
               (M(1,1)*M(2,3)*M(3,2)+M(1,2)*M(2,1)*M(3,3)+M(1,3)*M(2,2)*M(3,1))

end function determinant3
