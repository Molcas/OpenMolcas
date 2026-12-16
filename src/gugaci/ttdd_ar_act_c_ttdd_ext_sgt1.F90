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

subroutine ttdd_ar_act_c_ttdd_ext_sgt1(lin)
! t1d1(15-1)  ar(13)-
! t1d1(15-1)  ar(13)-c'(11)-

use gugaci_global, only: iml, imr, ipae, ipael, jml, jmr, jpad, jpadl, jud, just, lp_lwei, lp_rwei, lpnew_lwei, lpnew_rwei, &
                         lsm_inn, mhlp, mtype, norb_dz, norb_frz, vplp_w0, vplp_w1, vplpnew_w0, vplpnew_w1, w0_t1d1, w1_t1d1
use Symmetry_Info, only: Mul
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: lin
integer(kind=iwp) :: isma, iwal, iwar, iwdl, iwdr, lmi, lmj, lri, lrj, mpl
real(kind=wp) :: w0td1, w1td1
integer(kind=iwp), external :: iwalk_ad

isma = Mul(iml,imr)
do lri=norb_frz+1,norb_dz
  lmi = lsm_inn(lri)
  do lrj=norb_frz+1,lri-1
    lmj = lsm_inn(lrj)
    if ((jml /= Mul(lmi,lmj)) .or. (jmr /= lmj)) cycle
    w0td1 = w0_t1d1(1)
    w1td1 = w1_t1d1(1)
    if (mod(norb_dz-lri,2) == 1) then
      w0td1 = -w0td1
      w1td1 = -w1td1
    end if
    do mpl=1,mtype
      vplp_w0(mpl) = vplpnew_w0(mpl)*w0td1
      vplp_w1(mpl) = vplpnew_w1(mpl)*w1td1
    end do
    ! t1d1(15-1)  (11)ar(13)-
    iwdl = just(lrj,lri)
    iwdr = jud(lrj)
    do mpl=1,mhlp
      iwal = lpnew_lwei(mpl)
      iwar = lpnew_rwei(mpl)
      lp_lwei(mpl) = iwalk_ad(jpadl,ipael,iwal,iwdl)
      lp_rwei(mpl) = iwalk_ad(jpad,ipae,iwar,iwdr)
    end do
    if (lin == 6) then
      call ar_sd_ext_ar(43,lri,lrj,isma)
      call ar_sd_ext_rest(lri)
    end if
    if (lin == 13) then
      call ar_td_ext_ar(43,lri,lrj,isma)
      call ar_td_ext_rest(lri)
    end if
    if (lin == 23) call ar_dv_ext_ar(43,isma,lri,lrj)
  end do
  ! t1d1(15-1)  ar(13)-c'(11)-
  do lrj=lri+1,norb_dz
    lmj = lsm_inn(lrj)
    if ((jml /= Mul(lmi,lmj)) .or. (jmr /= lmj)) cycle
    w0td1 = w0_t1d1(1)
    w1td1 = w1_t1d1(1)
    if (mod(norb_dz-lri,2) == 1) then
      w0td1 = -w0td1
      w1td1 = -w1td1
    end if
    do mpl=1,mtype
      vplp_w0(mpl) = -vplpnew_w0(mpl)*w0td1
      vplp_w1(mpl) = -vplpnew_w1(mpl)*w1td1
    end do
    iwdl = just(lri,lrj)
    iwdr = jud(lrj)
    do mpl=1,mhlp
      iwal = lpnew_lwei(mpl)
      iwar = lpnew_rwei(mpl)
      lp_lwei(mpl) = iwalk_ad(jpadl,ipael,iwal,iwdl)
      lp_rwei(mpl) = iwalk_ad(jpad,ipae,iwar,iwdr)
    end do
    if (lin == 6) then
      call ar_sd_ext_ar(46,lri,lrj,isma)
      call ar_sd_ext_rest(lri)
    end if
    if (lin == 13) then
      call ar_td_ext_ar(46,lri,lrj,isma)
      call ar_td_ext_rest(lri)
    end if
    if (lin == 23) call ar_dv_ext_ar(46,isma,lri,lrj)
  end do
end do

end subroutine ttdd_ar_act_c_ttdd_ext_sgt1
