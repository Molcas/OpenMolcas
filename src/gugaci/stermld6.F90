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

subroutine stermld6(w,ww)
! d6: case d^r^r

use gugaci_global, only: v_sqtwo
use Constants, only: Zero
use Definitions, only: wp

implicit none
real(kind=wp), intent(out) :: w, ww

w = -v_sqtwo
ww = Zero

end subroutine stermld6
