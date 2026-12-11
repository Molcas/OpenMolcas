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

subroutine d1d_drl_act_br_sgt0(lin,lra)
! d1d(22-2) drl(12)-

use gugaci_global, only: ipae, ipael, jml, jpad, jpadl, jud, lp_lwei, lp_rwei, lpnew_lwei, lpnew_rwei, lsm_inn, mhlp, mtype, &
                         norb_dz, norb_frz, vplp_w0, vplp_w1, vplpnew_w1, w1_d1d
use Constants, only: Zero
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: lin, lra
integer(kind=iwp) :: iwal, iwar, iwdl, iwdr, lml, lrl, mpl
real(kind=wp) :: w1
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
  w1 = w1_d1d(2)
  do mpl=1,mtype
    vplp_w0(mpl) = Zero
    vplp_w1(mpl) = vplpnew_w1(mpl)*w1
  end do
  call drl_br_ext_al_new(lin,lrl,lra)
end do

end subroutine d1d_drl_act_br_sgt0
