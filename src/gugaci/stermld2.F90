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

subroutine stermld2(w,ww,ind1,jbr)
! d2: case d^r^l

use gugaci_global, only: v_onevsqtwo, v_sqtwo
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
    ww = -sqrt((b+One)/(b+Two))
  case default ! (2)
    w = -fq*v_onevsqtwo
    ww = fq*sqrt((b+Two)/(b*Two))
  case (3)
    w = -fq*v_onevsqtwo
    ww = -fq*sqrt(b/(b+b+Four))
  case (4)
    w = -fq*v_sqtwo
  case (5)
    ww = sqrt((b+One)/b)
end select

end subroutine stermld2
