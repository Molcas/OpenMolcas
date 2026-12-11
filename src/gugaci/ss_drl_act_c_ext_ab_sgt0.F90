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

!=======================================================================
! extern space -bl-ar or -br-al (ss,st,ts,tt)
! double occupied space drl-  (ss)
! active space -c"-
! spin great than 0
!=======================================================================

subroutine ss_drl_act_c_ext_ab_sgt0(lin)
! ss(1-16) (11)-drl(22)-         act -c"-
! ss(1-18) drl(11)-c"(22)-       act -c"-
! ss(1-19) drl(12)-c"(21)-       act -c"-
! ss(1-20) (11)-drl(33)-c"(22)-  act -c"-
! ss(1-20) drl(33)-c"(11)-c"(22)-act -c"-

use gugaci_global, only: ipae, ipael, jml, jmr, jpad, jpadl, just, lp_lwei, lp_rwei, lpnew_lwei, lpnew_rwei, lsm_inn, mhlp, mtype, &
                         norb_dz, norb_frz, vplp_w0, vplp_w1, vplpnew_w0, vplpnew_w1, w0_ss, w1_ss
use Symmetry_Info, only: Mul
use Constants, only: Zero
use Definitions, only: iwp

implicit none
integer(kind=iwp), intent(in) :: lin
integer(kind=iwp) :: iwal, iwar, iwdl, iwdr, lmi, lmij, lmj, lri, lrj, lrk, mpl
integer(kind=iwp), external :: iwalk_ad

do lri=norb_frz+1,norb_dz-1
  lmi = lsm_inn(lri)
  do lrj=lri+1,norb_dz
    lmj = lsm_inn(lrj)
    lmij = Mul(lmi,lmj)
    if ((lmij /= jml) .or. (lmij /= jmr)) cycle
    iwdl = just(lrj,lri)
    iwdr = iwdl
    do mpl=1,mhlp
      iwal = lpnew_lwei(mpl)
      iwar = lpnew_rwei(mpl)
      lp_lwei(mpl) = iwalk_ad(jpadl,ipael,iwal,iwdl)
      lp_rwei(mpl) = iwalk_ad(jpad,ipae,iwar,iwdr)
    end do
    ! ss(1-16) (11)-drl(22)-         act -c"-
    do mpl=1,mtype
      vplp_w0(mpl) = vplpnew_w0(mpl)*w0_ss(16)
      vplp_w1(mpl) = vplpnew_w1(mpl)*w1_ss(16)
    end do
    call drl_act_c_link_ext_ab(lin,lrj)
    ! ss(1-18) drl(11)-c"(22)-       act -c"-
    do mpl=1,mtype
      vplp_w0(mpl) = vplpnew_w0(mpl)*w0_ss(18)
      vplp_w1(mpl) = vplpnew_w1(mpl)*w1_ss(18)
    end do
    call drl_act_c_link_ext_ab(lin,lri)
    ! ss(1-20) (11)-drl(33)-c"(22)-  act -c"-
    ! ss(1-20) drl(33)-c"(11)-c"(22)-act -c"-
    do mpl=1,mtype
      vplp_w0(mpl) = vplpnew_w0(mpl)*w0_ss(20)
      vplp_w1(mpl) = Zero
    end do
    do lrk=1,norb_dz
      if (lrk == lri) cycle
      if (lrk == lrj) cycle
      call drl_act_c_link_ext_ab(lin,lrk)
    end do
  end do
end do

end subroutine ss_drl_act_c_ext_ab_sgt0
