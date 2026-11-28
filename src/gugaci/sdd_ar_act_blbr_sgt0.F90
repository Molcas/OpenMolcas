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

subroutine sdd_ar_act_blbr_sgt0(lin,jk)
! sdd(8-1) a&r(01)-
! sdd(8-2) (11)a&(23)-
! sdd(8-3) a&r(13)c'(21)-
! sdd(8-4) a&r(23)c'(11)-

use gugaci_global, only: iml, imr, intind_ijka, ipae, ipael, jml, jmr, jpad, jpadl, jud, just, lp_lwei, lp_rwei, lpnew_lwei, &
                         lpnew_rwei, lsm_inn, mhlp, mtype, norb_dz, norb_frz, vplp_w0, vplp_w1, vplpnew_w0, vplpnew_w1, w0_sd1, &
                         w1_sd1
use Symmetry_Info, only: Mul
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: lin, jk
integer(kind=iwp) :: ijk, intpos, isma, iwal, iwar, iwdl, iwdr, lmi, lmk, lri, lrk, mpl
real(kind=wp) :: w0sd1, w0sd2, w0sd3, w0sd4, w1sd1, w1sd2, w1sd3, w1sd4
integer(kind=iwp), external :: iwalk_ad

isma = Mul(iml,imr)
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
  ijk = lri-norb_frz+jk
  intpos = intind_ijka(ijk)
  ! sdd(8-1) a&r(01)-
  if ((jml == 1) .and. (lmi == jmr)) then
    iwdl = just(lri,lri)
    iwdr = jud(lri)
    do mpl=1,mtype
      vplp_w0(mpl) = vplpnew_w0(mpl)*w0sd1
      vplp_w1(mpl) = vplpnew_w1(mpl)*w0sd1
    end do
    do mpl=1,mhlp
      iwal = lpnew_lwei(mpl)
      iwar = lpnew_rwei(mpl)
      lp_lwei(mpl) = iwalk_ad(jpadl,ipael,iwal,iwdl)
      lp_rwei(mpl) = iwalk_ad(jpad,ipae,iwar,iwdr)
    end do
    call ar_bl_br_ext_al_new(lin,intpos,isma,1)
  end if
  !---------------------------------------------------------------------
  ! sdd(8-2) c(11)a&(23)-
  do mpl=1,mtype
    vplp_w0(mpl) = vplpnew_w0(mpl)*w0sd2
    vplp_w1(mpl) = vplpnew_w1(mpl)*w0sd2
  end do
  do lrk=norb_frz+1,lri-1
    lmk = lsm_inn(lrk)
    if ((lmk /= jmr) .or. (jml /= Mul(lmk,lmi))) cycle
    iwdl = just(lri,lrk)
    iwdr = jud(lrk)
    do mpl=1,mhlp
      iwal = lpnew_lwei(mpl)
      iwar = lpnew_rwei(mpl)
      lp_lwei(mpl) = iwalk_ad(jpadl,ipael,iwal,iwdl)
      lp_rwei(mpl) = iwalk_ad(jpad,ipae,iwar,iwdr)
    end do
    call ar_bl_br_ext_al_new(lin,intpos,isma,1)
  end do
  !---------------------------------------------------------------------
  ! sdd(8-3) a&r(13)c'(21)-
  do lrk=lri+1,norb_dz
    lmk = lsm_inn(lrk)
    if ((lmk /= jmr) .or. (jml /= Mul(lmi,lmk))) cycle
    iwdl = just(lrk,lri)
    iwdr = jud(lrk)
    do mpl=1,mhlp
      iwal = lpnew_lwei(mpl)
      iwar = lpnew_rwei(mpl)
      lp_lwei(mpl) = iwalk_ad(jpadl,ipael,iwal,iwdl)
      lp_rwei(mpl) = iwalk_ad(jpad,ipae,iwar,iwdr)
    end do
    do mpl=1,mtype
      vplp_w0(mpl) = -vplpnew_w0(mpl)*w0sd3
      vplp_w1(mpl) = -vplpnew_w1(mpl)*w0sd3
    end do
    call ar_bl_br_ext_al_new(lin,intpos,isma,1)
    ! sdd(8-4) a&r(23)c'(11)-
    iwdl = just(lri,lrk)
    iwdr = jud(lrk)
    do mpl=1,mhlp
      iwal = lpnew_lwei(mpl)
      iwar = lpnew_rwei(mpl)
      lp_lwei(mpl) = iwalk_ad(jpadl,ipael,iwal,iwdl)
      lp_rwei(mpl) = iwalk_ad(jpad,ipae,iwar,iwdr)
    end do
    do mpl=1,mtype
      vplp_w0(mpl) = -vplpnew_w0(mpl)*w0sd4
      vplp_w1(mpl) = -vplpnew_w1(mpl)*w0sd4
    end do
    call ar_bl_br_ext_al_new(lin,intpos,isma,1)
  end do
end do

end subroutine sdd_ar_act_blbr_sgt0
