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
! Prints a nice table in the output file for the initial velocities

subroutine DxPtTableWithoutMassForce(caption,time,natom,atom,xyz)

use Definitions, only: wp, iwp, u6

implicit none
character(len=15), intent(in) :: caption
integer(kind=iwp), intent(in) :: natom
real(kind=wp), intent(in) :: time, xyz(natom*3)
character(len=2), intent(in) :: atom(natom)
integer(kind=iwp) :: i, j

write(u6,*)
write(u6,*)
write(u6,*)

write(u6,102) caption,' (time = ',time,' a.u.):'
write(u6,*) '----------------------------------------------'
write(u6,*) '     No.  Atom    X          Y          Z'
write(u6,*) '----------------------------------------------'

do i=1,natom
  write(u6,103) '      ',i,atom(i),(xyz(3*(i-1)+j),j=1,3)
end do

write(u6,*) '----------------------------------------------'

write(u6,*)
write(u6,*)
write(u6,*)

102 format(a22,a7,f8.1,a)
103 format(a6,i4,a3,3f11.6)

end subroutine DxPtTableWithoutMassForce
