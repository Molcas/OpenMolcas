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

subroutine stt_arbl_act_c_dd_ext_sgt1()
! st1(4-1) ar(01)-bl(31)-
! st1(4-2) ar(23)-bl(31)-
! st1(4-3) ar(13)-c'(21)-bl(31)-
! st1(4-3) ar(13)-bl(31)-c"(21)-
! st1(4-4) ar(23)-c'(11)-bl(31)-
! st1(4-4) ar(23)-bl(31)-c"(11)-

use gugaci_global, only: ipae, ipael, jml, jmr, jpad, jpadl, just, lp_lwei, lp_rwei, lpnew_lwei, lpnew_rwei, lsm_inn, mhlp, mtype, &
                         norb_dz, norb_frz, vplp_w0, vplp_w1, vplpnew_w1, w1_st1
use Symmetry_Info, only: Mul
use Constants, only: Zero
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp) :: iwal, iwar, iwdl, iwdr, lmi, lmij, lmj, lmk, lmki, lmkj, lri, lrj, lrk, mpl, ni
real(kind=wp) :: w1ts1, w1ts2, w1ts3, w1ts4
integer(kind=iwp), external :: iwalk_ad

do lri=norb_frz+1,norb_dz-1
  lmi = lsm_inn(lri)
  do lrj=lri+1,norb_dz
    lmj = lsm_inn(lrj)
    lmij = Mul(lmi,lmj)
    w1ts1 = w1_st1(1)
    w1ts2 = w1_st1(2)
    w1ts3 = w1_st1(3)
    w1ts4 = w1_st1(4)
    ni = mod(lrj-lri,2)
    if (ni == 0) then
      w1ts1 = -w1ts1
      w1ts2 = -w1ts2
      w1ts3 = -w1ts3
      w1ts4 = -w1ts4
    end if
    if ((jml == 1) .and. (lmij == jmr)) then
      ! st1(4-1) ar(01)-bl(31)-
      iwdl = just(lri,lri)
      iwdr = just(lri,lrj)
      do mpl=1,mhlp
        iwal = lpnew_lwei(mpl)
        iwar = lpnew_rwei(mpl)
        lp_lwei(mpl) = iwalk_ad(jpadl,ipael,iwal,iwdl)
        lp_rwei(mpl) = iwalk_ad(jpad,ipae,iwar,iwdr)
      end do
      do mpl=1,mtype
        vplp_w0(mpl) = Zero
        vplp_w1(mpl) = vplpnew_w1(mpl)*w1ts1
      end do
      call ar_bl_dd_ext(lri,lrj,1)
    end if
    do lrk=norb_frz+1,lri-1
      lmk = lsm_inn(lrk)
      lmki = Mul(lmk,lmi)
      lmkj = Mul(lmk,lmj)
      if ((lmki == jml) .and. (lmkj == jmr)) then
        ! st1(4-2) (11)ar(23)-bl(31)-
        iwdl = just(lri,lrk)
        iwdr = just(lrk,lrj)
        do mpl=1,mhlp
          iwal = lpnew_lwei(mpl)
          iwar = lpnew_rwei(mpl)
          lp_lwei(mpl) = iwalk_ad(jpadl,ipael,iwal,iwdl)
          lp_rwei(mpl) = iwalk_ad(jpad,ipae,iwar,iwdr)
        end do
        do mpl=1,mtype
          vplp_w0(mpl) = Zero
          vplp_w1(mpl) = vplpnew_w1(mpl)*w1ts2
        end do
        call ar_bl_dd_ext(lri,lrj,1)
      end if
    end do
    do lrk=lri+1,lrj-1
      lmk = lsm_inn(lrk)
      lmki = Mul(lmk,lmi)
      lmkj = Mul(lmk,lmj)
      if ((lmki == jml) .and. (lmkj == jmr)) then
        ! st1(4-3) ar(13)-c'(21)-bl(31)-
        ! st1(4-4) ar(23)-c'(11)-bl(31)-
        iwdl = just(lrk,lri)
        iwdr = just(lrk,lrj)
        do mpl=1,mhlp
          iwal = lpnew_lwei(mpl)
          iwar = lpnew_rwei(mpl)
          lp_lwei(mpl) = iwalk_ad(jpadl,ipael,iwal,iwdl)
          lp_rwei(mpl) = iwalk_ad(jpad,ipae,iwar,iwdr)
        end do
        do mpl=1,mtype
          vplp_w0(mpl) = Zero
          vplp_w1(mpl) = -vplpnew_w1(mpl)*w1ts3
        end do
        call ar_bl_dd_ext(lri,lrj,1)
        iwdl = just(lri,lrk)
        iwdr = just(lrk,lrj)
        do mpl=1,mhlp
          iwal = lpnew_lwei(mpl)
          iwar = lpnew_rwei(mpl)
          lp_lwei(mpl) = iwalk_ad(jpadl,ipael,iwal,iwdl)
          lp_rwei(mpl) = iwalk_ad(jpad,ipae,iwar,iwdr)
        end do
        do mpl=1,mtype
          vplp_w0(mpl) = Zero
          vplp_w1(mpl) = -vplpnew_w1(mpl)*w1ts4
        end do
        call ar_bl_dd_ext(lri,lrj,1)
      end if
    end do
    ! st1(4-3) ar(13)-bl(31)-c"(21)-
    ! st1(4-4) ar(23)-bl(31)-c"(11)-
    do lrk=lrj+1,norb_dz
      lmk = lsm_inn(lrk)
      lmki = Mul(lmk,lmi)
      lmkj = Mul(lmk,lmj)
      if ((lmki == jml) .and. (lmkj == jmr)) then
        iwdl = just(lrk,lri)
        iwdr = just(lrj,lrk)
        do mpl=1,mhlp
          iwal = lpnew_lwei(mpl)
          iwar = lpnew_rwei(mpl)
          lp_lwei(mpl) = iwalk_ad(jpadl,ipael,iwal,iwdl)
          lp_rwei(mpl) = iwalk_ad(jpad,ipae,iwar,iwdr)
        end do
        do mpl=1,mtype
          vplp_w0(mpl) = Zero
          vplp_w1(mpl) = vplpnew_w1(mpl)*w1ts3
        end do
        call ar_bl_dd_ext(lri,lrj,1)
        iwdl = just(lri,lrk)
        iwdr = just(lrj,lrk)
        do mpl=1,mhlp
          iwal = lpnew_lwei(mpl)
          iwar = lpnew_rwei(mpl)
          lp_lwei(mpl) = iwalk_ad(jpadl,ipael,iwal,iwdl)
          lp_rwei(mpl) = iwalk_ad(jpad,ipae,iwar,iwdr)
        end do
        do mpl=1,mtype
          vplp_w0(mpl) = Zero
          vplp_w1(mpl) = vplpnew_w1(mpl)*w1ts4
        end do
        call ar_bl_dd_ext(lri,lrj,1)
      end if
    end do
  end do
end do

end subroutine stt_arbl_act_c_dd_ext_sgt1
