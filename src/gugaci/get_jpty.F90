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

subroutine get_jpty(jpadlr,jptyl,jptyr)

use Definitions, only: iwp

implicit none
integer(kind=iwp), intent(in) :: jpadlr
integer(kind=iwp), intent(out) :: jptyl, jptyr

select case (jpadlr)
  case default ! (1)
    jptyl = 4
    jptyr = 4
  case (2)
    jptyl = 4
    jptyr = 3
  case (3)
    jptyl = 3
    jptyr = 4
  case (4)
    jptyl = 4
    jptyr = 6
  case (5)
    jptyl = 6
    jptyr = 4
  case (6)
    jptyl = 4
    jptyr = 2
  case (7)
    jptyl = 2
    jptyr = 4
  case (8)
    jptyl = 4
    jptyr = 5
  case (9)
    jptyl = 5
    jptyr = 4
  case (10)
    jptyl = 4
    jptyr = 1
  case (11)
    jptyl = 3
    jptyr = 3
  case (12)
    jptyl = 6
    jptyr = 6
  case (13)
    jptyl = 3
    jptyr = 2
  case (14)
    jptyl = 2
    jptyr = 3
  case (15)
    jptyl = 6
    jptyr = 5
  case (16)
    jptyl = 5
    jptyr = 6
  case (17)
    jptyl = 3
    jptyr = 1
  case (18)
    jptyl = 6
    jptyr = 1
  case (19)
    jptyl = 2
    jptyr = 2
  case (20)
    jptyl = 5
    jptyr = 5
  case (21)
    jptyl = 2
    jptyr = 5
  case (22)
    jptyl = 5
    jptyr = 2
  case (23)
    jptyl = 2
    jptyr = 1
  case (24)
    jptyl = 5
    jptyr = 1
  case (25)
    jptyl = 1
    jptyr = 1
end select

end subroutine get_jpty
