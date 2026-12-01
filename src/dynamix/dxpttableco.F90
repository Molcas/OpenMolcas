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
! Prints a nice table in the output file

subroutine DxPtTableCo(caption,time,natom,atom,xyz,lastline,M,fo)

use Definitions, only: wp, iwp, u6

implicit none
character(len=15), intent(in) :: caption
integer(kind=iwp), intent(in) :: natom
real(kind=wp), intent(in) :: time, xyz(natom*3), M(natom), fo(natom*3)
character(len=2), intent(in) :: atom(natom)
character(len=80), intent(in) :: lastline
integer(kind=iwp) :: i, j, k

write(u6,*)
write(u6,*)
write(u6,*)

write(u6,100) caption,' (time = ',time,' a.u.):'
write(u6,102) '----------------------------------------------------------------------------------------------'
write(u6,102) '      No. Atom    X          Y          Z        Mass       F(x)         F(y)         F(z)'
write(u6,102) '----------------------------------------------------------------------------------------------'

do i=1,natom
  write(u6,101) i,atom(i),(xyz(3*(i-1)+j),j=1,3),M(i),(fo(3*(i-1)+k),k=1,3)
end do

write(u6,102) '----------------------------------------------------------------------------------------------'
write(u6,102) trim(lastline)

write(u6,*)
write(u6,*)
write(u6,*)

100 format(a22,a7,f8.1,a)
101 format(6x,i4,a3,3(1x,f10.6),1x,es9.2,3(1x,es12.5))
102 format(1x,a)

end subroutine DxPtTableCo
