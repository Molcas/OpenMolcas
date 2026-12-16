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
! double occupied space ar-bl-  (ss)
! active space -c"-
! spin great than 0
!=======================================================================

subroutine ss_arbl_act_c_ext_ab_sgt0(lin)
!-----------------------------------------------------------------------
! ss(1-1)  ar(01)-bl(32)-        act -c"-
! ss(1-3)  ar(13)-bl(20)-        act -c"-
! ss(1-6)  (11)-ar(23)-bl(32)-   act -c"-
! ss(1-7)  ar(13)-c'(21)-bl(32)- act -c"-
! ss(1-8)  ar(13)-c'(22)-bl(31)- act -c"-
! ss(1-9)  ar(23)-c'(11)-bl(32)- act -c"-
! ss(1-11) ar(13)-bl(31)-c"(22)- act -c"-
! ss(1-12) ar(13)-bl(32)-c"(21)- act -c"-
! ss(1-13) ar(23)-bl(31)-c"(12)- act -c"-
!-----------------------------------------------------------------------

use gugaci_global, only: ipae, ipael, jml, jmr, jpad, jpadl, just, lp_lwei, lp_rwei, lpnew_lwei, lpnew_rwei, lsm_inn, mhlp, mtype, &
                         norb_dz, norb_frz, vplp_w0, vplp_w1, vplpnew_w0, vplpnew_w1, w0_ss, w1_ss
use Symmetry_Info, only: Mul
use Constants, only: Zero
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: lin
integer(kind=iwp) :: iwal, iwar, iwdl, iwdr, lmi, lmij, lmj, lmk, lmki, lmkj, lri, lrj, lrk, mpl, ni
real(kind=wp) :: w0ss1, w0ss11, w0ss12, w0ss13, w0ss3, w0ss6, w0ss7, w0ss8, w0ss9, w1ss1, w1ss11, w1ss12, w1ss13, w1ss3, w1ss6, &
                 w1ss7, w1ss8, w1ss9
integer(kind=iwp), external :: iwalk_ad

do lri=norb_frz+1,norb_dz-1
  lmi = lsm_inn(lri)
  do lrj=lri+1,norb_dz
    lmj = lsm_inn(lrj)
    lmij = Mul(lmi,lmj)
    w0ss1 = w0_ss(1)
    w1ss1 = w1_ss(1)
    w0ss3 = w0_ss(3)
    w1ss3 = w1_ss(3)
    w0ss6 = w0_ss(6)
    w1ss6 = w1_ss(6)
    w0ss7 = w0_ss(7)
    w1ss7 = w1_ss(7)
    w0ss8 = w0_ss(8)
    w1ss8 = w1_ss(8)
    w0ss9 = w0_ss(9)
    w1ss9 = w1_ss(9)
    w0ss11 = w0_ss(11)
    w1ss11 = w1_ss(11)
    w0ss12 = w0_ss(12)
    w1ss12 = w1_ss(12)
    w0ss13 = w0_ss(13)
    w1ss13 = w1_ss(13)
    ni = mod(lrj-lri,2)
    if (ni == 0) then
      w0ss1 = -w0ss1
      w1ss1 = -w1ss1
      w0ss3 = -w0ss3
      w1ss3 = -w1ss3
      w0ss6 = -w0ss6
      w1ss6 = -w1ss6
      w0ss7 = -w0ss7
      w1ss7 = -w1ss7
      w0ss8 = -w0ss8
      w1ss8 = -w1ss8
      w0ss9 = -w0ss9
      w1ss9 = -w1ss9
      w0ss11 = -w0ss11
      w1ss11 = -w1ss11
      w0ss12 = -w0ss12
      w1ss12 = -w1ss12
      w0ss13 = -w0ss13
      w1ss13 = -w1ss13
    end if
    if ((jml == 1) .and. (lmij == jmr)) then
      ! ss(1-1)  ar(01)-bl(32)-        act -c"-
      iwdl = just(lri,lri)
      iwdr = just(lrj,lri)
      do mpl=1,mhlp
        iwal = lpnew_lwei(mpl)
        iwar = lpnew_rwei(mpl)
        lp_lwei(mpl) = iwalk_ad(jpadl,ipael,iwal,iwdl)
        lp_rwei(mpl) = iwalk_ad(jpad,ipae,iwar,iwdr)
      end do
      do mpl=1,mtype
        vplp_w0(mpl) = vplpnew_w0(mpl)*w0ss1
        vplp_w1(mpl) = vplpnew_w1(mpl)*w1ss1
      end do
      call arbl_act_c_link_ext_ab(lin,lri,lrj)
    end if
    if ((jmr == 1) .and. (lmij == jml)) then
      ! ss(1-3)  ar(13)-bl(20)-        act -c"-
      iwdl = just(lrj,lri)
      iwdr = just(lrj,lrj)
      do mpl=1,mhlp
        iwal = lpnew_lwei(mpl)
        iwar = lpnew_rwei(mpl)
        lp_lwei(mpl) = iwalk_ad(jpadl,ipael,iwal,iwdl)
        lp_rwei(mpl) = iwalk_ad(jpad,ipae,iwar,iwdr)
      end do
      do mpl=1,mtype
        vplp_w0(mpl) = vplpnew_w0(mpl)*w0ss3
        vplp_w1(mpl) = vplpnew_w1(mpl)*w1ss3
      end do
      call arbl_act_c_link_ext_ab(lin,lri,lrj)
    end if
    ! ss(1-6)  (11)-ar(23)-bl(32)-   act -c"-
    do mpl=1,mtype
      vplp_w0(mpl) = vplpnew_w0(mpl)*w0ss6
      vplp_w1(mpl) = vplpnew_w1(mpl)*w1ss6
    end do
    do lrk=norb_frz+1,lri-1
      lmk = lsm_inn(lrk)
      lmki = Mul(lmi,lmk)
      lmkj = Mul(lmj,lmk)
      if ((lmki == jml) .and. (lmkj == jmr)) then
        iwdl = just(lri,lrk)
        iwdr = just(lrj,lrk)
        do mpl=1,mhlp
          iwal = lpnew_lwei(mpl)
          iwar = lpnew_rwei(mpl)
          lp_lwei(mpl) = iwalk_ad(jpadl,ipael,iwal,iwdl)
          lp_rwei(mpl) = iwalk_ad(jpad,ipae,iwar,iwdr)
        end do
        call arbl_act_c_link_ext_ab(lin,lri,lrj)
      end if
    end do
    ! ss(1-7)  ar(13)-c'(21)-bl(32)- act -c"-
    do mpl=1,mtype
      vplp_w0(mpl) = -vplpnew_w0(mpl)*w0ss7
      vplp_w1(mpl) = -vplpnew_w1(mpl)*w1ss7
    end do
    do lrk=lri+1,lrj-1
      lmk = lsm_inn(lrk)
      lmki = Mul(lmk,lmi)
      lmkj = Mul(lmj,lmk)
      if ((lmki == jml) .and. (lmkj == jmr)) then
        iwdl = just(lrk,lri)
        iwdr = just(lrj,lrk)
        do mpl=1,mhlp
          iwal = lpnew_lwei(mpl)
          iwar = lpnew_rwei(mpl)
          lp_lwei(mpl) = iwalk_ad(jpadl,ipael,iwal,iwdl)
          lp_rwei(mpl) = iwalk_ad(jpad,ipae,iwar,iwdr)
        end do
        call arbl_act_c_link_ext_ab(lin,lri,lrj)
      end if
    end do
    ! ss(1-8)  ar(13)-c'(22)-bl(31)- act -c"-
    do mpl=1,mtype
      vplp_w0(mpl) = -vplpnew_w0(mpl)*w0ss8
      vplp_w1(mpl) = -vplpnew_w1(mpl)*w1ss8
    end do
    do lrk=lri+1,lrj-1
      lmk = lsm_inn(lrk)
      lmki = Mul(lmk,lmi)
      lmkj = Mul(lmk,lmj)
      if ((lmki == jml) .and. (lmkj == jmr)) then
        iwdl = just(lrk,lri)
        iwdr = just(lrk,lrj)
        do mpl=1,mhlp
          iwal = lpnew_lwei(mpl)
          iwar = lpnew_rwei(mpl)
          lp_lwei(mpl) = iwalk_ad(jpadl,ipael,iwal,iwdl)
          lp_rwei(mpl) = iwalk_ad(jpad,ipae,iwar,iwdr)
        end do
        call arbl_act_c_link_ext_ab(lin,lri,lrj)
      end if
    end do
    ! ss(1-9)  ar(23)-c'(11)-bl(32)- act -c"-
    do mpl=1,mtype
      vplp_w0(mpl) = -vplpnew_w0(mpl)*w0ss9
      vplp_w1(mpl) = -vplpnew_w1(mpl)*w1ss9
    end do
    do lrk=lri+1,lrj-1
      lmk = lsm_inn(lrk)
      lmki = Mul(lmk,lmi)
      lmkj = Mul(lmk,lmj)
      if ((lmki == jml) .and. (lmkj == jmr)) then
        iwdl = just(lri,lrk)
        iwdr = just(lrj,lrk)
        do mpl=1,mhlp
          iwal = lpnew_lwei(mpl)
          iwar = lpnew_rwei(mpl)
          lp_lwei(mpl) = iwalk_ad(jpadl,ipael,iwal,iwdl)
          lp_rwei(mpl) = iwalk_ad(jpad,ipae,iwar,iwdr)
        end do
        call arbl_act_c_link_ext_ab(lin,lri,lrj)
      end if
    end do
    ! ss(1-11) ar(13)-bl(31)-c"(22)- act -c"-
    do mpl=1,mtype
      vplp_w0(mpl) = vplpnew_w0(mpl)*w0ss11
      vplp_w1(mpl) = vplpnew_w1(mpl)*w1ss11
    end do
    do lrk=lrj+1,norb_dz
      lmk = lsm_inn(lrk)
      lmki = Mul(lmk,lmi)
      lmkj = Mul(lmk,lmj)
      if ((lmki == jml) .and. (lmkj == jmr)) then
        iwdl = just(lrk,lri)
        iwdr = just(lrk,lrj)
        do mpl=1,mhlp
          iwal = lpnew_lwei(mpl)
          iwar = lpnew_rwei(mpl)
          lp_lwei(mpl) = iwalk_ad(jpadl,ipael,iwal,iwdl)
          lp_rwei(mpl) = iwalk_ad(jpad,ipae,iwar,iwdr)
        end do
        call arbl_act_c_link_ext_ab(lin,lri,lrj)
      end if
    end do
    ! ss(1-12) ar(13)-bl(32)-c"(21)- act -c"-
    do mpl=1,mtype
      vplp_w0(mpl) = Zero
      vplp_w1(mpl) = vplpnew_w1(mpl)*w1ss12
    end do
    do lrk=lrj+1,norb_dz
      lmk = lsm_inn(lrk)
      lmki = Mul(lmk,lmi)
      lmkj = Mul(lmj,lmk)
      if ((lmki == jml) .and. (lmkj == jmr)) then
        iwdl = just(lrk,lri)
        iwdr = just(lrj,lrk)
        do mpl=1,mhlp
          iwal = lpnew_lwei(mpl)
          iwar = lpnew_rwei(mpl)
          lp_lwei(mpl) = iwalk_ad(jpadl,ipael,iwal,iwdl)
          lp_rwei(mpl) = iwalk_ad(jpad,ipae,iwar,iwdr)
        end do
        call arbl_act_c_link_ext_ab(lin,lri,lrj)
      end if
    end do
    ! ss(1-13) ar(23)-bl(31)-c"(12)- act -c"-
    do mpl=1,mtype
      vplp_w0(mpl) = vplpnew_w0(mpl)*w0ss13
      vplp_w1(mpl) = vplpnew_w1(mpl)*w1ss13
    end do
    do lrk=lrj+1,norb_dz
      lmk = lsm_inn(lrk)
      lmki = Mul(lmi,lmk)
      lmkj = Mul(lmk,lmj)
      if ((lmki == jml) .and. (lmkj == jmr)) then
        iwdl = just(lri,lrk)
        iwdr = just(lrk,lrj)
        do mpl=1,mhlp
          iwal = lpnew_lwei(mpl)
          iwar = lpnew_rwei(mpl)
          lp_lwei(mpl) = iwalk_ad(jpadl,ipael,iwal,iwdl)
          lp_rwei(mpl) = iwalk_ad(jpad,ipae,iwar,iwdr)
        end do
        call arbl_act_c_link_ext_ab(lin,lri,lrj)
      end if
    end do
  end do
end do

end subroutine ss_arbl_act_c_ext_ab_sgt0
