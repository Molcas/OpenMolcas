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

subroutine dd_drl_act_bl(lin,lra)
! dd(19-2) drl(22)-
! dd(19-3) drl(33)-c"(22)-
! dd(19-3) (22)drl(33)-

use gugaci_global, only: ipae, ipael, jml, jpad, jpadl, jud, lp_lwei, lp_rwei, lpnew_lwei, lpnew_rwei, lsm_inn, mhlp, mtype, &
                         norb_dz, norb_frz, vplp_w0, vplp_w1, vplpnew_w0, vplpnew_w1, w0_dd, w1_dd
use Constants, only: Zero
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: lin, lra
integer(kind=iwp) :: iwal, iwar, iwdl, iwdr, lml, lrk, lrl, mpl
real(kind=wp) :: w0, w1
integer(kind=iwp), external :: iwalk_ad

do lrl=norb_frz+1,norb_dz
  lml = lsm_inn(lrl)
  if (lml /= jml) cycle
  !---------------------------------------------------------------------
  iwdl = jud(lrl)
  iwdr = iwdl
  do mpl=1,mhlp
    iwal = lpnew_lwei(mpl)
    iwar = lpnew_rwei(mpl)
    lp_lwei(mpl) = iwalk_ad(jpadl,ipael,iwal,iwdl)
    lp_rwei(mpl) = iwalk_ad(jpad,ipae,iwar,iwdr)
  end do
  w0 = w0_dd(2)
  w1 = w1_dd(2)
  do mpl=1,mtype
    vplp_w0(mpl) = vplpnew_w0(mpl)*w0
    vplp_w1(mpl) = vplpnew_w1(mpl)*w1
  end do
  call drl_bl_ext_ar_new(lin,lrl,lra)

  w0 = w0_dd(3)
  w1 = Zero
  do mpl=1,mtype
    vplp_w0(mpl) = vplpnew_w0(mpl)*w0
    vplp_w1(mpl) = vplpnew_w1(mpl)*w1
  end do
  if (lra > norb_dz) then
    call drl_bl_sum_ar_new(lin,lrl,0,lra)
  else
    do lrk=1,norb_dz
      if (lrk == lrl) cycle
      call drl_bl_ext_ar_new(lin,lrk,lra)
    end do
  end if
  !do lrk=1,norb_dz
  !  if (lrk == lrl) cycle
  !  call drl_bl_ext_ar_new(lin,lrk,lra)
  !end do
end do

end subroutine dd_drl_act_bl
