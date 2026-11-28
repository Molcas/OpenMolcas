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

subroutine segmidc1(w,ww,ind1,jbr)
! case c1

use Constants, only: Zero, One, Three, Four
use Definitions, only: wp, iwp

implicit none
real(kind=wp), intent(out) :: w, ww
integer(kind=iwp), intent(in) :: ind1, jbr
real(kind=wp) :: b, fq

w = Zero
ww = Zero
! calculate w,ww
b = real(jbr,kind=wp)
if (mod(jbr,2) == 0) fq = One
if (mod(jbr,2) /= 0) fq = -One
select case (ind1)
  case default ! (1)
    w = One
  case (2)
    w = One
  case (3)
    w = fq/sqrt((b*b+Four*b+Four))
  case (4)
    w = -sqrt((b+One)*(b+Three)/(b*b+Four*b+Four))
  case (5)
    w = -One
  case (6)
    w = One
  case (7)
    w = sqrt((b+One)*(b-One)/(b*b))
  case (8)
    w = fq/b
  case (9)
    w = -One
  case (10)
    w = -One
end select
ww = w

end subroutine segmidc1
