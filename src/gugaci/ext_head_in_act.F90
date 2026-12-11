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

subroutine ext_head_in_act()

use gugaci_global, only: ipaety, jml, jmr, logic_dh, ns_sm
use Symmetry_Info, only: Mul

implicit none

logic_dh = .false.
jml = Mul(jml,ns_sm)
jmr = Mul(jmr,ns_sm)
select case (ipaety)
  case default ! (10)
    call sv_ext_head_in_act()
  case (17)
    call tv_ext_head_in_act()
  case (23)
    call dv_ext_head_in_act()
  case (26)
    call vd_ext_head_in_act()
  case (1:9,11:16,18:22,24:25)
end select
jml = Mul(jml,ns_sm)
jmr = Mul(jmr,ns_sm)

end subroutine ext_head_in_act
