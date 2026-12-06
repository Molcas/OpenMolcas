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
! Reads the velocities from RUNFILE

subroutine Get_Velocity(vel,natom3)

use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: natom3
real(kind=wp), intent(out) :: vel(natom3)

call Get_dArray('Velocities',vel,natom3)

end subroutine Get_Velocity
