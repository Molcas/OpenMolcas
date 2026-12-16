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

subroutine sdd_ar_act_c_sd_ext_sgt0(lin)
! sd1(8-1)    ar(01)-
! sd1(8-2)    (11)ar(23)-
! sd1(8-3)    ar(13)-c'(21)-
! sd1(8-4)    ar(23)-c'(11)-

use gugaci_global, only: iml, imr, ipae, ipael, jml, jmr, jpad, jpadl, jud, just, lp_lwei, lp_rwei, lpnew_lwei, lpnew_rwei, &
                         lsm_inn, mhlp, mtype, norb_dz, norb_frz, vplp_w0, vplp_w1, vplpnew_w0, vplpnew_w1, w0_sd1, w1_sd1
use Symmetry_Info, only: Mul
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: lin
integer(kind=iwp) :: isma, iwal, iwar, iwdl, iwdr, lmi, lmij, lmj, lri, lrj, mpl, ni
real(kind=wp) :: w0sd1, w0sd2, w0sd3, w0sd4, w1sd1, w1sd3, w1sd4
integer(kind=iwp), external :: iwalk_ad

isma = Mul(iml,imr)
do lri=norb_frz+1,norb_dz
  lmi = lsm_inn(lri)
  if ((jml /= 1) .or. (jmr /= lmi)) cycle
  w0sd1 = w0_sd1(1)
  w1sd1 = w1_sd1(1)
  if (mod(norb_dz-lri,2) == 1) then
    w0sd1 = -w0sd1
    w1sd1 = -w1sd1
  end if
  iwdl = just(lri,lri)
  iwdr = jud(lri)
  do mpl=1,mhlp
    iwal = lpnew_lwei(mpl)
    iwar = lpnew_rwei(mpl)
    lp_lwei(mpl) = iwalk_ad(jpadl,ipael,iwal,iwdl)
    lp_rwei(mpl) = iwalk_ad(jpad,ipae,iwar,iwdr)
  end do
  do mpl=1,mtype
    vplp_w0(mpl) = vplpnew_w0(mpl)*w0sd1
    vplp_w1(mpl) = vplpnew_w1(mpl)*w1sd1
  end do
  if (lin == 6) then
    call ar_sd_ext_ar(26,lri,lrj,isma)
    call ar_sd_ext_rest(lri)
  end if
  if (lin == 13) then
    call ar_td_ext_ar(26,lri,lrj,isma)
    call ar_td_ext_rest(lri)
  end if
  if (lin == 23) call ar_dv_ext_ar(26,isma,lri,lrj)   !ar_dv
end do

do lri=norb_frz+1,norb_dz
  lmi = lsm_inn(lri)
  do lrj=lri+1,norb_dz
    lmj = lsm_inn(lrj)
    lmij = Mul(lmi,lmj)
    if (lmij /= jml) cycle

    if (lmi == jmr) then
      iwdl = just(lrj,lri)
      iwdr = jud(lri)
      w0sd2 = w0_sd1(2)
      !w1sd2 = w0_sd1(2)
      ni = mod(norb_dz-lrj,2)
      if (ni == 1) then
        !w1sd2 = -w1sd2
        w0sd2 = -w0sd2
      end if
      ! sd1(8-2)    (11)ar(23)-
      do mpl=1,mtype
        vplp_w0(mpl) = vplpnew_w0(mpl)*w0sd2
        vplp_w1(mpl) = vplpnew_w1(mpl)*w0sd2
      end do
      do mpl=1,mhlp
        iwal = lpnew_lwei(mpl)
        iwar = lpnew_rwei(mpl)
        lp_lwei(mpl) = iwalk_ad(jpadl,ipael,iwal,iwdl)
        lp_rwei(mpl) = iwalk_ad(jpad,ipae,iwar,iwdr)
      end do
      if (lin == 6) then
        call ar_sd_ext_ar(25,lrj,lri,isma)
        call ar_sd_ext_rest(lrj)
      end if
      if (lin == 13) then
        call ar_td_ext_ar(25,lrj,lri,isma)
        call ar_td_ext_rest(lrj)
      end if
      if (lin == 23) call ar_dv_ext_ar(25,isma,lrj,lri)   !ar_dv
    end if
    ! sd1(8-3)    ar(13)-c'(21)-
    ! sd1(8-4)    ar(23)-c'(11)-
    if (lmj /= jmr) cycle
    w0sd3 = w0_sd1(3)
    w1sd3 = w1_sd1(3)
    w0sd4 = w0_sd1(4)
    w1sd4 = w1_sd1(4)
    ni = mod(norb_dz-lri,2)
    if (ni == 0) then
      w0sd3 = -w0sd3
      w1sd3 = -w1sd3
      w0sd4 = -w0sd4
      w1sd4 = -w1sd4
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
      if (lin == 6) then
        call ar_sd_ext_ar(29,lri,lrj,isma)
        call ar_sd_ext_rest(lri)
      end if
      if (lin == 13) then
        call ar_td_ext_ar(29,lri,lrj,isma)
        call ar_td_ext_rest(lri)
      end if
      if (lin == 23) call ar_dv_ext_ar(29,isma,lri,lrj)   !ar_dv
      iwdl = just(lri,lrj)
      iwdr = jud(lrj)
      do mpl=1,mtype
        vplp_w0(mpl) = vplpnew_w0(mpl)*w0sd4
        vplp_w1(mpl) = vplpnew_w1(mpl)*w1sd4
      end do
      do mpl=1,mhlp
        iwal = lpnew_lwei(mpl)
        iwar = lpnew_rwei(mpl)
        lp_lwei(mpl) = iwalk_ad(jpadl,ipael,iwal,iwdl)
        lp_rwei(mpl) = iwalk_ad(jpad,ipae,iwar,iwdr)
      end do
      if (lin == 6) then
        call ar_sd_ext_ar(57,lri,lrj,isma)
        call ar_sd_ext_rest(lri)
      end if
      if (lin == 13) then
        call ar_td_ext_ar(57,lri,lrj,isma)
        call ar_td_ext_rest(lri)
      end if
      if (lin == 23) call ar_dv_ext_ar(57,isma,lri,lrj)   !ar_dv
    end if
  end do
end do

end subroutine sdd_ar_act_c_sd_ext_sgt0
