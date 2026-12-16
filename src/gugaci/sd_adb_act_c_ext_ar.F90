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

subroutine sd_adb_act_c_ext_ar(lin)
! sd(6-3) a&r(13)c'(22)-
! sd(6-10) d&r&l(12)b^l(23)
! sd(6-15) d&r&l(33)b^l(13)c'(22)

use gugaci_global, only: iml, imr, intind_ijka, ipae, ipael, jml, jmr, jpad, jpadl, jud, just, lp_lwei, lp_rwei, lpnew_lwei, &
                         lpnew_rwei, lsm_inn, mhlp, mtype, ngw2, ngw3, norb_dz, norb_frz, vplp_w0, vplp_w1, vplpnew_w0, &
                         vplpnew_w1, w0_sd, w1_sd
use Symmetry_Info, only: Mul
use Constants, only: Zero
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: lin
integer(kind=iwp) :: ijk, intpos, isma, iwal, iwar, iwdl, iwdr, lmd, lmi, lmij, lmj, lrd, lri, lrj, lrk, mpl, ni
real(kind=wp) :: w0sd10, w0sd15, w0sd3, w0sd6, w0sd7, w1sd10, w1sd15, w1sd3, w1sd6, w1sd7
integer(kind=iwp), external :: iwalk_ad

isma = Mul(iml,imr)
do lri=norb_frz+1,norb_dz
  lmi = lsm_inn(lri)
  do lrj=lri+1,norb_dz
    lmj = lsm_inn(lrj)
    lmij = Mul(lmi,lmj)
    if (lmij /= jml) cycle
    if (lmi == jmr) then
      iwdl = just(lrj,lri)
      iwdr = jud(lri)
      w0sd10 = w0_sd(10)
      w1sd10 = w1_sd(10)
      ni = mod(norb_dz-lrj,2)
      if (ni == 1) then
        w0sd10 = -w0sd10
        w1sd10 = -w1sd10
      end if
      ! sd(6-10) d&r&l(12)b^l(23)
      do mpl=1,mhlp
        iwal = lpnew_lwei(mpl)
        iwar = lpnew_rwei(mpl)
        lp_lwei(mpl) = iwalk_ad(jpadl,ipael,iwal,iwdl)
        lp_rwei(mpl) = iwalk_ad(jpad,ipae,iwar,iwdr)
      end do
      do mpl=1,mtype
        vplp_w0(mpl) = vplpnew_w0(mpl)*w0sd10
        vplp_w1(mpl) = vplpnew_w1(mpl)*w1sd10
      end do
      call drl_bl_ext_ar_new(lin,lri,lrj)
    end if
    ! sd(6-3) a&r(13)c'(22)-
    w0sd3 = w0_sd(3)
    w1sd3 = w1_sd(3)
    w0sd15 = w0_sd(15)
    w1sd15 = w1_sd(15)
    ni = mod(norb_dz-lri,2)
    if (ni == 0) then
      w0sd3 = -w0sd3
      w1sd3 = -w1sd3
      w0sd15 = -w0sd15
      w1sd15 = -w1sd15
    end if
    if (lmj == jmr) then
      iwdl = just(lrj,lri)
      iwdr = jud(lrj)
      do mpl=1,mtype
        vplp_w0(mpl) = vplpnew_w0(mpl)*w0sd3
        vplp_w1(mpl) = vplpnew_w1(mpl)*w1sd3
      end do
      do mpl=1,mhlp
        iwal = lpnew_lwei(mpl)
        iwar = lpnew_rwei(mpl)
        lp_lwei(mpl) = iwalk_ad(jpadl,ipael,iwal,iwdl)
        lp_rwei(mpl) = iwalk_ad(jpad,ipae,iwar,iwdr)
      end do
      if (lin == 13) then
        call ar_td_ext_ar(57,lri,lrj,isma)
        call ar_td_ext_rest(lri)
      end if
      if (lin == 6) then
        call ar_sd_ext_ar(57,lri,lrj,isma)
        call ar_sd_ext_rest(lri)
      end if
      if (lin == 23) call ar_dv_ext_ar(57,isma,lri,lrj) !ar_dv
      ! sd(6-15) d&r&l(33)b^l(13)c'(22)
      do mpl=1,mtype
        vplp_w0(mpl) = vplpnew_w0(mpl)*w0sd15
        vplp_w1(mpl) = Zero
      end do
      do lrk=1,lri-1
        call drl_bl_ext_ar_new(lin,lrk,lri)
      end do
    end if
    ! sd(6-6) a&r(13)b&r(23)b^r(32)
    do lrd=lrj+1,norb_dz
      lmd = lsm_inn(lrd)
      if (lmd /= jmr) cycle

      w0sd6 = w0_sd(6)
      w1sd6 = w1_sd(6)
      ni = mod(lrj-lri+norb_dz-lrd,2)
      if (ni == 0) then
        w0sd6 = -w0sd6
        w1sd6 = -w1sd6
      end if
      iwdl = just(lrj,lri)
      iwdr = jud(lrd)
      do mpl=1,mtype
        vplp_w0(mpl) = vplpnew_w0(mpl)*w0sd6
        vplp_w1(mpl) = vplpnew_w1(mpl)*w1sd6
      end do
      do mpl=1,mhlp
        iwal = lpnew_lwei(mpl)
        iwar = lpnew_rwei(mpl)
        lp_lwei(mpl) = iwalk_ad(jpadl,ipael,iwal,iwdl)
        lp_rwei(mpl) = iwalk_ad(jpad,ipae,iwar,iwdr)
      end do
      ijk = lri-norb_frz+ngw2(lrj-norb_frz)+ngw3(lrd-norb_frz)
      intpos = intind_ijka(ijk)
      call ar_br_br_ext_ar_new(lin,intpos,isma)
    end do
    ! sd(6-7) a&r(13)b&l(32)b^l(23)
    do lrd=lri+1,lrj-1
      lmd = lsm_inn(lrd)
      if (lmd /= jmr) cycle
      iwdl = just(lrj,lri)
      iwdr = jud(lrd)
      w0sd7 = w0_sd(7)
      w1sd7 = w1_sd(7)
      ni = mod(lrj-lri+norb_dz-lrd,2)
      if (ni == 0) then
        w0sd7 = -w0sd7
        w1sd7 = -w1sd7
      end if
      do mpl=1,mtype
        vplp_w0(mpl) = vplpnew_w0(mpl)*w0sd7
        vplp_w1(mpl) = vplpnew_w1(mpl)*w1sd7
      end do
      do mpl=1,mhlp
        iwal = lpnew_lwei(mpl)
        iwar = lpnew_rwei(mpl)
        lp_lwei(mpl) = iwalk_ad(jpadl,ipael,iwal,iwdl)
        lp_rwei(mpl) = iwalk_ad(jpad,ipae,iwar,iwdr)
      end do
      ijk = lri-norb_frz+ngw2(lrd-norb_frz)+ngw3(lrj-norb_frz)
      intpos = intind_ijka(ijk)
      call ar_bl_bl_ext_ar_new(lin,intpos,isma,1)
    end do
  end do
end do

end subroutine sd_adb_act_c_ext_ar
