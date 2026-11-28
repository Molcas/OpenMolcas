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

subroutine prMom(a,m,n)

use Definitions, only: wp, iwp, u6

implicit none
character(len=*), intent(in) :: a
integer(kind=iwp), intent(in) :: n
complex(kind=wp), intent(in) :: M(3,n,n)
integer(kind=iwp) :: i, j, l
character(len=50) :: fmtline
character, parameter :: proj(3) = ['X','Y','Z']

write(u6,*)
write(u6,'(2a)') 'print: ',a
write(fmtline,'(a,i2,a)') '(',n,'(2f9.4,1x))'
do l=1,3
  write(u6,'(2a)') 'projection: ',proj(l)
  do i=1,n
    write(u6,fmtline) (M(l,i,j),j=1,n)
  end do
  write(u6,*)
end do

end subroutine prMom
