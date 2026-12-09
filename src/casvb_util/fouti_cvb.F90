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
! Copyright (C) 1996-2006, Thorstein Thorsteinsson                     *
!               1996-2006, David L. Cooper                             *
!***********************************************************************

subroutine fouti_cvb(fi,ni,a1,a2)

use Definitions, only: wp, iwp, u6

implicit none
integer(kind=iwp), intent(in) :: ni
real(kind=wp), intent(in) :: fi(ni)
character(len=*), intent(in) :: a1, a2
integer(kind=iwp) :: i, ichar0, ichar9, ipos
logical(kind=iwp) :: done
character(len=46) :: b2
character(len=15) :: b1
character(len=12) :: b3
real(kind=wp), parameter :: hge = 1.0e20_wp

b1 = a1
b2 = a2
b3 = '     ......'
write(u6,'(/,1x,3a)') b1,b2,b3
b2 = ''
! Find IPOS : position of I index in string
ichar0 = ichar('0',kind=iwp)
ichar9 = ichar('9',kind=iwp)
done = .false.
do ipos=15,1,-1
  if ((ichar(b1(ipos:ipos),kind=iwp) >= ichar0) .and. (ichar(b1(ipos:ipos),kind=iwp) <= ichar9)) then
    done = .true.
    exit
  end if
end do
if (.not. done) then
  write(u6,*) ' Fatal error in FOUTI!'
  call abend_cvb()
end if
do i=1,ni
  if (abs(fi(i)) /= hge) then
    write(b1(ipos:ipos),'(i1)') i
    write(b3,'(es12.4)') fi(i)
    write(u6,'(1x,3a)') b1,b2,b3
  end if
end do

end subroutine fouti_cvb
