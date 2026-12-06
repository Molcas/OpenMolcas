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
! This Subroutine writes the velocities to the file 'velocity.xyz'

subroutine DxWtVel(vel,natom3)

use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: natom3
real(kind=wp), intent(in) :: vel(natom3)
integer(kind=iwp) :: filenum, i
character(len=80) :: filename
integer(kind=iwp), external :: IsFreeUnit

filenum = IsFreeUnit(81)
filename = 'velocity.xyz'
call Molcas_Open(filenum,filename)
write(filenum,100) (vel(i),i=1,natom3)
close(filenum)

100 format(3es18.10)

end subroutine DxWtVel
