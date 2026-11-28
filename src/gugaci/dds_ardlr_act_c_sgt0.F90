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

subroutine dds_ardlr_act_c_sgt0(lin)
!=======================================================================
! dds(9-1) ar(13)-drl(30)-
!=======================================================================

use gugaci_global, only: ipae, ipael, jml, jpad, jpadl, jud, just, lp_lwei, lp_rwei, lpnew_lwei, lpnew_rwei, lsm_inn, mhlp, mtype, &
                         norb_dz, norb_frz, vplp_w0, vplp_w1, vplpnew_w0, w0_d1s
use Constants, only: Zero
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: lin
integer(kind=iwp) :: iwal, iwar, iwdl, iwdr, lmd, lrd, lri, mpl, ni
real(kind=wp) :: w0ds1
integer(kind=iwp), external :: iwalk_ad

do lri=norb_frz+1,norb_dz
  do lrd=norb_frz+1,lri-1
    lmd = lsm_inn(lrd)
    if (lmd /= jml) cycle
    iwdr = just(lri,lri)
    iwdl = jud(lrd)
    do mpl=1,mhlp
      iwal = lpnew_lwei(mpl)
      iwar = lpnew_rwei(mpl)
      lp_lwei(mpl) = iwalk_ad(jpadl,ipael,iwal,iwdl)
      lp_rwei(mpl) = iwalk_ad(jpad,ipae,iwar,iwdr)
    end do
    w0ds1 = w0_d1s(1)
    ni = mod(norb_dz-lrd,2)
    if (ni == 0) w0ds1 = -w0ds1
    do mpl=1,mtype
      vplp_w0(mpl) = vplpnew_w0(mpl)*w0ds1
      vplp_w1(mpl) = Zero
    end do
    call ar_drl_ext_al_new(lin,lrd,lri)
  end do
end do

end subroutine dds_ardlr_act_c_sgt0
