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

subroutine tttt_drl_act_c_dd_ext_sgt1()
! t1t1(12-2)  drl(11)-
! t1t1(12-2)  drl(11)-c"(11)-
! t1t1(12-3)  drl(33)-
! t1t1(12-3)  drl(33)-c"(11)-
! t1t1(12-3)  drl(33)-c"(11)-c"(11)-

use gugaci_global, only: ipae, ipael, jml, jmr, jpad, jpadl, just, lp_lwei, lp_rwei, lpnew_lwei, lpnew_rwei, lsm_inn, mhlp, mtype, &
                         norb_dz, norb_frz, vplp_w0, vplp_w1, vplpnew_w0, vplpnew_w1, w0_t1t1, w1_t1t1
use Symmetry_Info, only: Mul
use Constants, only: Zero
use Definitions, only: iwp

implicit none
integer(kind=iwp) :: iwal, iwar, iwdl, iwdr, lmi, lmij, lmj, lri, lrj, lrk, mpl
integer(kind=iwp), external :: iwalk_ad

do lri=norb_frz+1,norb_dz-1
  lmi = lsm_inn(lri)
  do lrj=lri+1,norb_dz
    lmj = lsm_inn(lrj)
    lmij = Mul(lmi,lmj)
    if ((lmij /= jml) .or. (lmij /= jmr)) cycle
    ! t1t1(12-2)  drl(11)-
    ! t1t1(12-2)  drl(11)-c"(11)-
    do mpl=1,mtype
      vplp_w0(mpl) = vplpnew_w0(mpl)*w0_t1t1(2)
      vplp_w1(mpl) = vplpnew_w1(mpl)*w1_t1t1(2)
    end do
    iwdl = just(lri,lrj)
    iwdr = iwdl
    do mpl=1,mhlp
      iwal = lpnew_lwei(mpl)
      iwar = lpnew_rwei(mpl)
      lp_lwei(mpl) = iwalk_ad(jpadl,ipael,iwal,iwdl)
      lp_rwei(mpl) = iwalk_ad(jpad,ipae,iwar,iwdr)
    end do
    call drl_dd_ext(lri)
    call drl_dd_ext(lrj)
    do mpl=1,mtype
      vplp_w0(mpl) = vplpnew_w0(mpl)*w0_t1t1(3)
      vplp_w1(mpl) = Zero
    end do
    do lrk=1,norb_dz
      if (lrk == lri) cycle
      if (lrk == lrj) cycle
      ! t1t1(12-3)  drl(33)-
      ! t1t1(12-3)  drl(33)-c"(11)-
      ! t1t1(12-3)  drl(33)-c"(11)-c"(11)-
      call drl_dd_ext(lrk)
    end do
  end do
end do

end subroutine tttt_drl_act_c_dd_ext_sgt1
