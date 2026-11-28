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

subroutine sv_drt_ci_new()

use gugaci_global, only: idisk_array, idisk_lp, iml, ipae, ipael, jml, jmr, jpad, jpadl, jpadlr, linelp, logic_g13, logic_g36a, &
                         lpblock_sv, v_sqtwo, w0g13a, w0g36a, w1g36a
use Constants, only: Zero, One
use Definitions, only: iwp

implicit none
integer(kind=iwp) :: jptyl, jptyr, lpb

w0g36a = -One
w1g36a = Zero
w0g13a = -v_sqtwo

!iltype = 4
!irtype = 1
logic_g36a = .true.
logic_g13 = .false.

idisk_lp = idisk_array(10)

do lpb=1,lpblock_sv
  call read_lp()
  ipael = iml+17
  ipae = 1
  if (iml == 1) logic_g13 = .true.
  call get_jpty(jpadlr,jptyl,jptyr)
  call get_jp(jptyl,jml,jpadl,1)
  call get_jp(jptyr,jmr,jpad,1)
  !jmlr = Mul(jml,jmr)
  if (linelp <= 12) then
    call sv_ext_head_in_act()
  else
    call sv_ext_head_in_dbl()
  end if
end do

end subroutine sv_drt_ci_new
