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

subroutine stmh(isq,w,ww,mw,ind1,jbr)

use gugaci_global, only: v_onevsqtwo, v_sqtwo
use Constants, only: Zero, One, Two, Three
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(out) :: isq, mw
real(kind=wp), intent(out) :: w, ww
integer(kind=iwp), intent(in) :: ind1, jbr
real(kind=wp) :: b, fq

mw = 0
isq = 0
w = Zero
ww = Zero
! calculate w,w
b = real(jbr,kind=wp)
if (mod(jbr,2) == 0) fq = One
if (mod(jbr,2) /= 0) fq = -One
select case (ind1)
  case default ! (1)
    w = -fq*v_onevsqtwo
    ww = -fq*sqrt((b-One)/(b+b+Two))
  case (2)
    w = -fq*v_onevsqtwo
    ww = fq*sqrt((b+Three)/(b+b+Two))
  case (3)
    w = fq*v_sqtwo
end select
if (abs(ww) > 1.0e-13_wp) mw = 2
if (abs(w) > 1.0e-13_wp) mw = mw+1
isq = 401

end subroutine stmh
