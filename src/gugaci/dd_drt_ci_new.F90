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

! calculate dd, ss and tt space

subroutine dd_drt_ci_new()

use gugaci_global, only: idisk_array, idisk_lp, iml, imr, int_dd_drl, int_dd_offset, ipae, ipael, jml, jmr, jpad, jpadl, jpadlr, &
                         linelp, lpblock_dd, v_onevsqtwo, v_sqthreevsqtwo, w0gdd, w1gdd
use Definitions, only: iwp

implicit none
integer(kind=iwp) :: jptyl, jptyr, lpb

w0gdd = v_onevsqtwo
w1gdd = -v_sqthreevsqtwo
idisk_lp = idisk_array(3)

do lpb=1,lpblock_dd
  call read_lp()
  IpaeL = iml+1
  Ipae = imr+1
  int_dd_drl = int_dd_offset(iml,imr)
  call logicg_dd(iml,imr)
  call get_jpty(jpadlr,jptyl,jptyr)
  call get_jp(jptyl,jml,jpadl,1)
  call get_jp(jptyr,jmr,jpad,1)
  !JMLR = Mul(JML,JMR)
  if (linelp <= 12) then
    call dd_ext_head_in_act()
  else
    call dd_ext_head_in_dbl()
  end if
end do

end subroutine dd_drt_ci_new
