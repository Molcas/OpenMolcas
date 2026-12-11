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

subroutine tv_drt_ci_new()

use gugaci_global, only: idisk_array, idisk_lp, iml, ipae, ipael, jml, jmr, jpad, jpadl, jpadlr, linelp, lpblock_tv
use Definitions, only: iwp

implicit none
integer(kind=iwp) :: jptyl, jptyr, lpb

!iltype = 3
!irtype = 1
!w0_d48 = Zero
!w1_d48 = v_sqthree

idisk_lp = idisk_array(6)

do lpb=1,lpblock_tv
  call read_lp()
  ipael = iml+9
  ipae = 1
  call get_jpty(jpadlr,jptyl,jptyr)
  call get_jp(jptyl,jml,jpadl,1)
  call get_jp(jptyr,jmr,jpad,1)
  !jmlr = Mul(jml,jmr)
  if (linelp <= 12) then
    call tv_ext_head_in_act()
  else
    call tv_ext_head_in_dbl()
  end if
end do

end subroutine tv_drt_ci_new
