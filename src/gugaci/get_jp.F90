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

subroutine get_jp(ity,nms,jp,id)

use gugaci_global, only: ns_sm
use Symmetry_Info, only: Mul
use Definitions, only: iwp

implicit none
integer(kind=iwp), intent(in) :: ity, nms, id
integer(kind=iwp), intent(out) :: jp
integer(kind=iwp) :: ms

ms = nms
if (id == 1) ms = Mul(nms,ns_sm)
select case (ity)
  case default ! (1)
    jp = 1
  case (2)
    jp = 1+ms
  case (3)
    jp = 9+ms
  case (4)
    jp = 17+ms
  case (5)
    jp = 25+ms
  case (6)
    jp = 33+ms
end select

end subroutine get_jp
