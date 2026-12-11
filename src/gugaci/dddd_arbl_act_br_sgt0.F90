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

subroutine dddd_arbl_act_br_sgt0(lin,lra)
! d1d1(20-1) a&r(13)-b&l(31)-

use gugaci_global, only: iml, imr, intind_ijka, ipae, ipael, jml, jmr, jpad, jpadl, jud, lp_lwei, lp_rwei, lpnew_lwei, lpnew_rwei, &
                         lsm_inn, mhlp, mtype, ngw2, ngw3, norb_dz, norb_frz, vplp_w0, vplp_w1, vplpnew_w0, vplpnew_w1, w0_d1d1, &
                         w1_d1d1
use Symmetry_Info, only: Mul
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: lin, lra
integer(kind=iwp) :: ijk, intpos, isma, iwal, iwar, iwdl, iwdr, lml, lmr, lrl, lrr, mpl, ni
real(kind=wp) :: w0dd1, w1dd1
integer(kind=iwp), external :: iwalk_ad

isma = Mul(iml,imr)
do lrl=norb_frz+1,norb_dz-1
  lml = lsm_inn(lrl)
  if (lml /= jml) cycle
  do lrr=lrl+1,norb_dz
    lmr = lsm_inn(lrr)
    if (lmr /= jmr) cycle
    ijk = lrl-norb_frz+ngw2(lrr-norb_frz)+ngw3(lra-norb_frz)
    intpos = intind_ijka(ijk)
    w0dd1 = w0_d1d1(1)
    w1dd1 = w1_d1d1(1)
    ni = mod(lrr-lrl,2)
    if (ni == 0) w0dd1 = -w0dd1
    if (ni == 0) w1dd1 = -w1dd1
    do mpl=1,mtype
      vplp_w0(mpl) = vplpnew_w0(mpl)*w0dd1
      vplp_w1(mpl) = vplpnew_w1(mpl)*w1dd1
    end do

    iwdl = jud(lrl)
    iwdr = jud(lrr)
    do mpl=1,mhlp
      iwal = lpnew_lwei(mpl)
      iwar = lpnew_rwei(mpl)
      lp_lwei(mpl) = iwalk_ad(jpadl,ipael,iwal,iwdl)
      lp_rwei(mpl) = iwalk_ad(jpad,ipae,iwar,iwdr)
    end do
    call ar_bl_br_ext_al_new(lin,intpos,isma,1)
    !-------------------------------------------------------------------
  end do
end do

end subroutine dddd_arbl_act_br_sgt0
