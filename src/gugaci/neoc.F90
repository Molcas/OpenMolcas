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

subroutine neoc(kcoe,nocc,tcoe)

use Constants, only: Zero, Half
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: kcoe
integer(kind=iwp), intent(out) :: nocc
real(kind=wp), intent(out) :: tcoe

nocc = 1
tcoe = kcoe
if (kcoe == 0) nocc = 0
if (kcoe == 100) tcoe = Zero
if (kcoe == 200) then
  nocc = 2
  tcoe = -Half
end if

end subroutine neoc
