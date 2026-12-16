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

subroutine smidc2(isq,w,ww,mw,ind1,jbr)

use Constants, only: Zero, One, Two, Three
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(out) :: isq, mw
real(kind=wp), intent(out) :: w, ww
integer(kind=iwp), intent(in) :: ind1, jbr
real(kind=wp) :: b

w = Zero
ww = Zero
isq = 0
mw = 0
! calculate w,ww
b = real(jbr,kind=wp)
select case (ind1)
  case default ! (1)
    !write(u6,*) 'this is case c2'
    w = One
    ww = One
  case (2)
    w = -One
    ww = -sqrt((b-One)*(b+Two)/(b*b+b))
  case (3)
    w = -One
    ww = -sqrt(b*(b+Three)/(b*b+Three*b+Two))
  case (4)
    w = One
    ww = One
end select
isq = 302

end subroutine smidc2
