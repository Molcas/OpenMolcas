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

subroutine d1v_ar_act_brbr_ext(lin,jk)
! d1v(24-1)  ar(13)-
! d1v(24-2)  drl(33)-bl(13)-

use gugaci_global, only: iml, imr, intind_ijka, ipae, ipael, jml, jpad, jpadl, jud, lp_lwei, lp_rwei, lpnew_lwei, lpnew_rwei, &
                         lsm_inn, mhlp, mtype, norb_dz, norb_frz, vplp_w0, vplp_w1, vplpnew_w0, vplpnew_w1, w0_d1v
use Symmetry_Info, only: Mul
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: lin, jk
integer(kind=iwp) :: ijk, intpos, isma, iwal, iwar, iwdl, iwdr, lmd, lrd, mpl, ni
real(kind=wp) :: w0
integer(kind=iwp), external :: iwalk_ad

isma = Mul(iml,imr)
do lrd=norb_frz+1,norb_dz
  lmd = lsm_inn(lrd)
  if (lmd /= jml) cycle
  ni = mod(norb_dz-lrd,2)
  w0 = w0_d1v(1)
  if (ni == 1) w0 = -w0_d1v(1)
  !.....................................................................
  ! d1v(24-1) ar(13)-
  iwdl = jud(lrd)
  iwdr = 0
  do mpl=1,mtype
    vplp_w0(mpl) = vplpnew_w0(mpl)*w0
    vplp_w1(mpl) = vplpnew_w1(mpl)*w0
  end do
  do mpl=1,mhlp
    iwal = lpnew_lwei(mpl)
    iwar = lpnew_rwei(mpl)
    lp_lwei(mpl) = iwalk_ad(jpadl,ipael,iwal,iwdl)
    lp_rwei(mpl) = iwalk_ad(jpad,ipae,iwar,iwdr)
  end do
  ijk = lrd-norb_frz+jk
  intpos = intind_ijka(ijk)
  call ar_br_br_ext_ar_new(lin,intpos,isma)
end do

end subroutine d1v_ar_act_brbr_ext
