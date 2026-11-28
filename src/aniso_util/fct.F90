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

function fct(n)
! this function provides correct answer till n=169 only

use Constants, only: One
use Definitions, only: wp, iwp, u6

implicit none
real(kind=wp) :: fct
integer(kind=iwp), intent(in) :: n
integer(kind=iwp) :: i
real(kind=wp) :: xct, xlim

xct = One
fct = One
if (n < 0) then
  write(u6,'(A,i0)') 'FCT:  N<0 !'
  write(u6,'(A,i0)') 'N = ',N
  write(u6,'(A   )') 'It is an impossible case.'
  fct = -9.0e99_wp
  return

else if (n == 0) then
  return

else if ((n > 0) .and. (n <= 169)) then
  xlim = huge(xct)/real(n,kind=wp)
  do i=1,n
    if (xct > xlim) then
      write(u6,'(A,i0)') 'FCT:   N = ',N
      write(u6,'(A)') 'Factorial of overflows current precision.'
      write(u6,'(A)') 'Use higher numerical precision, or rethink your algorithm.'
      call abend()
    end if
    xct = xct*real(i,kind=wp)
  end do

else
  write(u6,'(A,i0)') 'FCT:   N = ',N
  write(u6,'(A)') 'Factorial of N>169 overflows on x86_64'
  write(u6,'(A)') 'Use higher numerical precision, or rethink your algorithm.'
end if

fct = xct

end function fct
