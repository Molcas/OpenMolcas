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

subroutine dd_ext_head_in_act()

use gugaci_global, only: linelp, logic_dh, nlg1, nlg2
use Definitions, only: iwp

implicit none
integer(kind=iwp) :: lrai, lraj

LOGIC_DH = .false.
LRAI = NLG1
LRAJ = NLG2
! line=5 A&r-B&l<-->EXT
if (LINELP == 5) call Ar_BL_DD_EXT(lrai,lraj,1)
! line=9 D&rl<-->EXT
if (LINELP == 9) call Drl_DD_EXT(lrai)

end subroutine dd_ext_head_in_act
