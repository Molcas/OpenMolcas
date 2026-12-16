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

subroutine ss_drl_act_bl(lin,lra)
!=======================================================================
! ss(1)    act -bl-
! ss(1-16) (11)-drl(22)-
! ss(1-17) drl(22)-c"(11)-
! ss(1-18) drl(11)-c"(22)-
! ss(1-19) drl(12)-c"(21)-
! ss(1-20) drl(33)-c"(11)-c"(22)-
! ss(1-20) (11)drl(33)-c"(22)-
! ss(1-20) (11)(22)drl(33)-
!=======================================================================

use gugaci_global, only: ipae, ipael, jml, jpad, jpadl, just, lp_lwei, lp_rwei, lpnew_lwei, lpnew_rwei, lsm_inn, mhlp, mtype, &
                         norb_dz, norb_frz, vplp_w0, vplp_w1, vplpnew_w0, vplpnew_w1, w0_ss, w1_ss
use Symmetry_Info, only: Mul
use Constants, only: Zero
use Definitions, only: iwp

implicit none
integer(kind=iwp), intent(in) :: lin, lra
integer(kind=iwp) :: iwal, iwar, iwdl, iwdr, lmi, lmij, lmj, lri, lrj, lrk, mpl
integer(kind=iwp), external :: iwalk_ad

do lri=norb_frz+1,norb_dz
  lmi = lsm_inn(lri)
  if (jml == 1) then
    ! ss(1-20) drl(33)-c"(00)-
    iwdl = just(lri,lri)
    iwdr = iwdl
    do mpl=1,mhlp
      iwal = lpnew_lwei(mpl)
      iwar = lpnew_rwei(mpl)
      lp_lwei(mpl) = iwalk_ad(jpadl,ipael,iwal,iwdl)
      lp_rwei(mpl) = iwalk_ad(jpad,ipae,iwar,iwdr)
    end do
    do mpl=1,mtype
      vplp_w0(mpl) = vplpnew_w0(mpl)*w0_ss(20)
      vplp_w1(mpl) = Zero
    end do
    if (lra > norb_dz) then
      call drl_bl_sum_ar_new(lin,lri,0,lra)
    else
      do lrk=1,norb_dz
        if (lrk == lri) cycle
        call drl_bl_ext_ar_new(lin,lrk,lra)
      end do
    end if
    !do lrk=1,norb_dz
    !  if (lrk == lri) cycle
    !  call drl_bl_ext_ar_new(lin,lrk,lra)
    !end do
  end if
  do lrj=lri+1,norb_dz
    lmj = lsm_inn(lrj)
    lmij = Mul(lmi,lmj)
    if (lmij /= jml) cycle
    iwdl = just(lri,lrj)
    iwdr = iwdl
    do mpl=1,mhlp
      iwal = lpnew_lwei(mpl)
      iwar = lpnew_rwei(mpl)
      lp_lwei(mpl) = iwalk_ad(jpadl,ipael,iwal,iwdl)
      lp_rwei(mpl) = iwalk_ad(jpad,ipae,iwar,iwdr)
    end do
    ! ss(1-15) (22)-drl(11)-
    do mpl=1,mtype
      vplp_w0(mpl) = vplpnew_w0(mpl)*w0_ss(15)
      vplp_w1(mpl) = vplpnew_w1(mpl)*w1_ss(15)
    end do
    call drl_bl_ext_ar_new(lin,lrj,lra)
    ! ss(1-17) drl(22)-c"(11)-
    do mpl=1,mtype
      vplp_w0(mpl) = vplpnew_w0(mpl)*w0_ss(17)
      vplp_w1(mpl) = vplpnew_w1(mpl)*w1_ss(17)
    end do
    call drl_bl_ext_ar_new(lin,lri,lra)
    ! ss(1-20) drl(33)-c"(22)-c"(11)-
    ! ss(1-20) (22)drl(33)-c"(11)-
    ! ss(1-20) (22)(11)-drl(33)
    do mpl=1,mtype
      vplp_w0(mpl) = vplpnew_w0(mpl)*w0_ss(20)
      vplp_w1(mpl) = Zero
    end do
    if (lra > norb_dz) then
      call drl_bl_sum_ar_new(lin,lri,lrj,lra)
    else
      do lrk=1,norb_dz
        if (lrk == lri) cycle
        if (lrk == lrj) cycle
        call drl_bl_ext_ar_new(lin,lrk,lra)
      end do
    end if
    !do lrk=1,norb_dz
    !  if (lrk == lri) cycle
    !  if (lrk == lrj) cycle
    !  call drl_bl_ext_ar_new(lin,lrk,lra)
    !end do
  end do
end do

end subroutine ss_drl_act_bl
