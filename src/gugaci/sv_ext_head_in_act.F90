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

subroutine sv_ext_head_in_act()

use gugaci_global, only: linelp, logic_dh, nlg1, nlg2
use Definitions, only: iwp

implicit none
integer(kind=iwp) :: lra, lrai, lraj

logic_dh = .false.

if (linelp == 3) then
  ! line=3 a&r--b&r<-->b^r-a^r
  lrai = nlg1
  lraj = nlg2
  call ar_br_sv_ext_br_ar(lrai,lraj)
end if
if (linelp == 8) then
  ! line=8 d&rr<-->b^r-a^r
  lra = nlg1
  call drr_sv_ext_br_ar(lra)
end if

end subroutine sv_ext_head_in_act
