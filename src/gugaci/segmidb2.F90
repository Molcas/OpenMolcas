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

subroutine segmidb2(w,ww,ind1,jbr)
! segmid b2(b^r)

use gugaci_global, only: v_onevsqtwo
use Constants, only: Zero, One, Two, Four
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
    ww = -sqrt((b+One)/(b+Two))
  case default ! (3)
    w = -sqrt(b/(b+b+Two))
    ww = sqrt((b+Two)/(b+b+Two))
  case (4)
    w = fq*sqrt((b+Two)/(b+b+Two))
    ww = fq*sqrt(b/(b+b+Two))
  case (5)
    w = fq*v_onevsqtwo
    ww = fq*sqrt((b+Two)/(b+b))
  case (6)
    w = v_onevsqtwo
    ww = -sqrt(b/(b+b+Four))
  case (7)
    ww = fq
  case (8)
    ww = fq*sqrt((b+One)/b)
end select

end subroutine segmidb2
