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

subroutine segmidc2(w,ww,ind1,jbr)
! case c2

use Constants, only: Zero, One, Two, Three, Four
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
  case (1)
    ww = One
  case (2)
    ww = -One
  case (3)
    ww = -fq*sqrt(Two/((b+Two)*(b+Three)))
  case (4)
    ww = -sqrt((b+One)*(b+Four)/((b+Two)*(b+Three)))
  case (5)
    ww = One
  case default ! (6)
    w = One
    ww = One
  case (7)
    w = -One
    ww = -sqrt((b-One)*(b+Two)/(b*b+b))
  case (8)
    ww = -fq*sqrt(Two/(b*b+Three*b+Two))
  case (9)
    ww = fq*sqrt(Two/(b*(b+One)))
  case (10)
    w = -One
    ww = -sqrt(b*(b+Three)/(b*b+Three*b+Two))
  case (11)
    w = One
    ww = One
  case (12)
    ww = One
  case (13)
    ww = -sqrt((b-Two)*(b+One)/(b*b-b))
  case (14)
    ww = fq*sqrt(Two/(b*b-b))
  case (15)
    ww = -One
  case (16)
    ww = One
end select

end subroutine segmidc2
