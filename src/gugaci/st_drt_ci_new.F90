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

subroutine st_drt_ci_new()

use gugaci_global, only: idisk_array, idisk_lp, idownwei_g131415, iml, imr, ipae, ipael, iseg_downwei, jml, jmr, jpad, jpadl, &
                         jpadlr, linelp, lpblock_st, nvalue_space_ss
use Symmetry_Info, only: Mul
use Definitions, only: iwp

implicit none
integer(kind=iwp) :: imlr, jptyl, jptyr, lpb

call external_space_plpmode_value_ST()
idisk_lp = idisk_array(12)

do lpb=1,lpblock_st
  call read_lp()
  IpaeL = iml+17
  Ipae = imr+9
  imlr = Mul(iml,imr)
  idownwei_g131415 = iseg_downwei(9+iml)  !(17+iml)???
  nvalue_space_ss = iseg_downwei(9+imlr)
  call logicg_st(iml,imr,4,3)             ! irtype=4(S),3(T)
  call get_jpty(jpadlr,jptyl,jptyr)
  call get_jp(jptyl,jml,jpadl,1)
  call get_jp(jptyr,jmr,jpad,1)
  !JMLR = Mul(JML,JMR)
  if (linelp <= 12) then
    call st_ext_head_in_act()
  else
    call st_ext_head_in_dbl()
  end if
end do

end subroutine st_drt_ci_new
