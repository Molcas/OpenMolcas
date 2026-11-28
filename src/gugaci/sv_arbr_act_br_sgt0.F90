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

subroutine sv_arbr_act_br_sgt0(lin,lra)

use gugaci_global, only: iml, imr, intind_ijka, ipae, ipael, jb_sys, jml, jpad, jpadl, just, lp_lwei, lp_rwei, lpnew_lwei, &
                         lpnew_rwei, lsm_inn, mhlp, mtype, ngw2, ngw3, norb_dz, norb_frz, vplp_w0, vplp_w1, vplpnew_w0, &
                         vplpnew_w1, w0_sv, w1_sv
use Symmetry_Info, only: Mul
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: lin, lra
integer(kind=iwp) :: ijk, intpos, isma, iwal, iwar, iwdl, iwdr, lmi, lmij, lmj, lri, lrj, mpl, ni
real(kind=wp) :: w0sv1, w1sv1
integer(kind=iwp), external :: iwalk_ad

isma = Mul(iml,imr)
do lri=norb_frz+1,norb_dz
  lmi = lsm_inn(lri)
  do lrj=lri,norb_dz
    lmj = lsm_inn(lrj)
    lmij = Mul(lmi,lmj)
    if (lmij /= jml) cycle
    w0sv1 = w0_sv(1)
    w1sv1 = w1_sv(1)
    ni = mod(lrj-lri,2)
    if (ni == 0) then
      w0sv1 = -w0sv1
      w1sv1 = -w1sv1
    end if
    !-------------------------------------------------------------------
    if (lri /= lrj) then
      ! sv(10-1) ar(13)-br(23)-
      if (jb_sys > 0) then
        iwdl = just(lrj,lri)
        iwdr = 0
        do mpl=1,mhlp
          iwal = lpnew_lwei(mpl)
          iwar = lpnew_rwei(mpl)
          lp_lwei(mpl) = iwalk_ad(jpadl,ipael,iwal,iwdl)
          lp_rwei(mpl) = iwalk_ad(jpad,ipae,iwar,iwdr)
        end do
        do mpl=1,mtype
          vplp_w0(mpl) = vplpnew_w0(mpl)*w0sv1
          vplp_w1(mpl) = vplpnew_w1(mpl)*w1sv1
        end do
        ijk = lri-norb_frz+ngw2(lrj-norb_frz)+ngw3(lra-norb_frz)
        intpos = intind_ijka(ijk)
        call ar_br_br_ext_ar_new(lin,intpos,isma)
      end if
    end if
  end do
end do

end subroutine sv_arbr_act_br_sgt0
