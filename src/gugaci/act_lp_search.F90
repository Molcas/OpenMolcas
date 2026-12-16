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

subroutine act_lp_search(id,iptyl,iptyr)

use gugaci_global, only: iml, imr, ipae, ipael, jml, jmr, jpad, jpadl, jpadlr, jpae, jpael, map_jplr, ndim, ng_sm, ns_sm, nu_ad, &
                         nu_ae
use Definitions, only: iwp

implicit none
integer(kind=iwp), intent(in) :: id, iptyl, iptyr
integer(kind=iwp) :: ide, ipaer, jml_, jmlend, jmlsta, jmr_, jmrend, jmrsta, jpadr, jpaer, jptyl, jptyr, jptyrend

call get_jp(iptyl,iml,ipael,0)
call get_jp(iptyr,imr,ipaer,0)

jpael = nu_ae(ipael)
jpaer = nu_ae(ipaer)
if ((jpael == 0) .or. (jpaer == 0)) return
ide = 0
if ((iptyl == 4) .and. (iptyr == 4)) ide = 1
if ((iptyl == 4) .and. (iptyr == 3)) ide = 2
if ((iptyl == 3) .and. (iptyr == 4)) ide = 2
do jptyl=1,6            !1,6???
  jptyrend = 6
  if (jptyl == 1) jptyrend = 1
  jmlsta = 1
  jmlend = ng_sm
  if (jptyl == 1) jmlsta = ns_sm
  if (jptyl == 1) jmlend = ns_sm
  do jml_=jmlsta,jmlend
    jml = jml_          ! jml is in global module, is this necessary?
    call get_jp(jptyl,jml,jpadl,0)
    if (nu_ad(jpadl) == 0) cycle
    jpad = jpadl
    jpae = jpael
    ipae = ipael
    call seg_drt()
    if (ndim == 0) cycle
    call copy_to_drtl()
    do jptyr=1,jptyrend
      jmrsta = 1
      jmrend = ng_sm
      if (jptyr == 1) jmrsta = ns_sm
      if (jptyr == 1) jmrend = ns_sm
      do jmr_=jmrsta,jmrend
        jmr = jmr_      ! jmr is in global module, is this necessary?
        call get_jp(jptyr,jmr,jpadr,0)
        if (nu_ad(jpadr) == 0) cycle
        jpad = jpadr
        jpae = jpaer
        ipae = ipaer
        call seg_drt()
        if (ndim == 0) cycle
        jpadlr = map_jplr(jptyl,jptyr)
        if (id == 1) call lp_head_in_dbl_1()
        if (id == 2) call lp_head_in_dbl_2()
        if (id == 3) call lp_head_in_dbl_3(ide)
        if (id == 4) call lp_head_in_dbl_4()
        if (jpadl /= jpadr) cycle
        if (id == 1) call lp_head_in_act_1()
        if (id == 2) call lp_head_in_act_2()
        if (id == 3) call lp_head_in_act_3(ide)
        if (id == 4) call lp_head_in_act_4()
      end do
    end do
  end do
end do

end subroutine act_lp_search
