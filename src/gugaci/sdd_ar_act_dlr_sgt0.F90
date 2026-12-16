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

subroutine sdd_ar_act_dlr_sgt0(lin,lra)
! sd1(8-1)    ar(01)-
! sd1(8-2)    (11)ar(23)-
! sd1(8-3)    ar(13)-c'(21)-
! sd1(8-4)    ar(23)-c'(11)-

use gugaci_global, only: ipae, ipael, jml, jmr, jpad, jpadl, jud, just, lp_lwei, lp_rwei, lpnew_lwei, lpnew_rwei, lsm_inn, mhlp, &
                         mtype, norb_dz, norb_frz, vplp_w0, vplp_w1, vplpnew_w0, vplpnew_w1, w0_sd1, w1_sd1
use Symmetry_Info, only: Mul
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: lin, lra
integer(kind=iwp) :: iwal, iwar, iwdl, iwdr, lmi, lmj, lri, lrj, mpl
real(kind=wp) :: w0sd1, w0sd2, w0sd3, w0sd4, w1sd1, w1sd2, w1sd3, w1sd4
integer(kind=iwp), external :: iwalk_ad

do lri=norb_frz+1,norb_dz
  lmi = lsm_inn(lri)
  w0sd1 = w0_sd1(1)
  w1sd1 = w1_sd1(1)
  w0sd2 = w0_sd1(2)
  w1sd2 = w1_sd1(2)
  w0sd3 = w0_sd1(3)
  w1sd3 = w1_sd1(3)
  w0sd4 = w0_sd1(4)
  w1sd4 = w1_sd1(4)
  if (mod(norb_dz-lri,2) == 1) then
    w0sd1 = -w0sd1
    w1sd1 = -w1sd1
    w0sd2 = -w0sd2
    w1sd2 = -w1sd2
    w0sd3 = -w0sd3
    w1sd3 = -w1sd3
    w0sd4 = -w0sd4
    w1sd4 = -w1sd4
  end if
  ! sd1(8-1)    ar(01)-
  if ((jml == 1) .and. (jmr == lmi)) then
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
    call ar_drl_ext_al_new(lin,lri,lra)
  end if
  ! sd1(8-2)    (11)ar(23)-
  do mpl=1,mtype
    vplp_w0(mpl) = vplpnew_w0(mpl)*w0sd2
    vplp_w1(mpl) = vplpnew_w1(mpl)*w1sd2
  end do
  do lrj=norb_frz+1,lri-1
    lmj = lsm_inn(lrj)
    if ((jml /= Mul(lmi,lmj)) .or. (jmr /= lmj)) cycle
    iwdl = just(lri,lrj)
    iwdr = jud(lrj)
    do mpl=1,mhlp
      iwal = lpnew_lwei(mpl)
      iwar = lpnew_rwei(mpl)
      lp_lwei(mpl) = iwalk_ad(jpadl,ipael,iwal,iwdl)
      lp_rwei(mpl) = iwalk_ad(jpad,ipae,iwar,iwdr)
    end do
    call ar_drl_ext_al_new(lin,lri,lra)
  end do
  ! sd1(8-3)    ar(13)-c'(21)-
  do lrj=lri+1,norb_dz
    lmj = lsm_inn(lrj)
    if ((jml /= Mul(lmi,lmj)) .or. (jmr /= lmj)) cycle
    iwdl = just(lrj,lri)
    iwdr = jud(lrj)
    do mpl=1,mtype
      vplp_w0(mpl) = -vplpnew_w0(mpl)*w0sd3
      vplp_w1(mpl) = -vplpnew_w1(mpl)*w1sd3
    end do
    do mpl=1,mhlp
      iwal = lpnew_lwei(mpl)
      iwar = lpnew_rwei(mpl)
      lp_lwei(mpl) = iwalk_ad(jpadl,ipael,iwal,iwdl)
      lp_rwei(mpl) = iwalk_ad(jpad,ipae,iwar,iwdr)
    end do
    call ar_drl_ext_al_new(lin,lri,lra)
    ! sd1(8-4)    ar(23)-c'(11)-
    iwdl = just(lri,lrj)
    iwdr = jud(lrj)
    do mpl=1,mtype
      vplp_w0(mpl) = -vplpnew_w0(mpl)*w0sd4
      vplp_w1(mpl) = -vplpnew_w1(mpl)*w1sd4
    end do
    do mpl=1,mhlp
      iwal = lpnew_lwei(mpl)
      iwar = lpnew_rwei(mpl)
      lp_lwei(mpl) = iwalk_ad(jpadl,ipael,iwal,iwdl)
      lp_rwei(mpl) = iwalk_ad(jpad,ipae,iwar,iwdr)
    end do
    call ar_drl_ext_al_new(lin,lri,lra)
  end do
end do

end subroutine sdd_ar_act_dlr_sgt0
