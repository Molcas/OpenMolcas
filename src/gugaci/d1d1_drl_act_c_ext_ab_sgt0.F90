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

subroutine d1d1_drl_act_c_ext_ab_sgt0(lin)
! d1d1(20-2) drl(11)-
! d1d1(20-3) drl(33)-
! d1d1(20-3) drl(33)-c"(11)-

use gugaci_global, only: ipae, ipael, jml, jmr, jpad, jpadl, jud, lp_lwei, lp_rwei, lpnew_lwei, lpnew_rwei, lsm_inn, mhlp, mtype, &
                         norb_dz, norb_frz, vplp_w0, vplp_w1, vplpnew_w0, vplpnew_w1, w0_d1d1, w1_d1d1
use Constants, only: Zero
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: lin
integer(kind=iwp) :: iwal, iwar, iwdl, iwdr, lmi, lri, lrk, mpl
real(kind=wp) :: w0dd2, w0dd3, w1dd2
integer(kind=iwp), external :: iwalk_ad

if (jml /= jmr) return
w0dd2 = w0_d1d1(2)
w1dd2 = w1_d1d1(2)
w0dd3 = w0_d1d1(3)
do lri=norb_frz+1,norb_dz
  lmi = lsm_inn(lri)
  if (lmi /= jml) cycle
  ! d1d1(20-2) drl(11)-
  do mpl=1,mtype
    vplp_w0(mpl) = vplpnew_w0(mpl)*w0dd2
    vplp_w1(mpl) = vplpnew_w1(mpl)*w1dd2
  end do
  iwdl = jud(lri)
  iwdr = iwdl
  do mpl=1,mhlp
    iwal = lpnew_lwei(mpl)
    iwar = lpnew_rwei(mpl)
    lp_lwei(mpl) = iwalk_ad(jpadl,ipael,iwal,iwdl)
    lp_rwei(mpl) = iwalk_ad(jpad,ipae,iwar,iwdr)
  end do
  call drl_act_c_link_ext_ab(lin,lri)
  do mpl=1,mtype
    vplp_w0(mpl) = vplpnew_w0(mpl)*w0dd3
    vplp_w1(mpl) = Zero
  end do
  ! d1d1(20-3) drl(33)-
  ! d1d1(20-3) drl(33)-c"(11)-
  do lrk=1,norb_dz
    if (lrk == lri) cycle
    call drl_act_c_link_ext_ab(lin,lrk)
  end do
  !call drl_act_c_link_ext_ab_sum(lin,lri,0)
end do

end subroutine d1d1_drl_act_c_ext_ab_sgt0
