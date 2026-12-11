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

subroutine ar_td_ext_rest(lri)

use gugaci_global, only: icnt_base, ihy, ihyl, ilsegdownwei, iml, imr, ipae, ipael, irsegdownwei, iseg_downwei, jpad, jpad_upwei, &
                         jpadl, jphy, logic_dh, logic_grad, lp_lwei, lp_rwei, lpnew_lwei, lpnew_rwei, mtype, ndim, nstaval, &
                         nvalue, value_lpext, value_lpext1, vplp_w0, vplpnew_w0, w0_sdplp
use Constants, only: One
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: lri
integer(kind=iwp) :: ihypos, iiext, ilpend, ilpsta, ilw, in_, iplp, irw, iw0, iwal, iwal0, iwar, iwar0, iwd, iwuplwei
real(kind=wp) :: w0_old, w0multi
integer(kind=iwp), external :: iwalk_ad

iwuplwei = jpad_upwei(jpadl)
ilsegdownwei = iseg_downwei(ipael)
irsegdownwei = iseg_downwei(ipae)

if (logic_grad) then
  call gsd_ext_sequence_g(3,iml,imr,lri)

  w0_old = One
  do iw0=1,mtype
    w0_sdplp = vplpnew_w0(iw0)
    if (logic_dh) w0_sdplp = vplp_w0(iw0)
    w0multi = w0_sdplp/w0_old
    w0_old = w0_sdplp
    do iiext=1,icnt_base
      value_lpext(iiext) = value_lpext(iiext)*w0multi
      value_lpext1(iiext) = value_lpext1(iiext)*w0multi
    end do
    ilpsta = nstaval(iw0)+1
    ilpend = nstaval(iw0)+nvalue(iw0)
    do iplp=ilpsta,ilpend
      if (logic_dh) then              !lp_head is in dbl_space
        ilw = lp_lwei(iplp)
        irw = lp_rwei(iplp)
        call complete_sd_ar_ext_loop_g(ilw,irw,ilsegdownwei)
      else                            !lp_head is in act_spa
        ihypos = jphy(iplp)
        ndim = ihy(ihypos)
        iwal0 = lpnew_lwei(iplp)
        iwar0 = lpnew_rwei(iplp)
        do in_=1,ndim
          iwal = iwal0+ihyl(ihypos+in_)
          iwar = iwar0+ihy(ihypos+in_)
          do iwd=0,iwuplwei-1
            ilw = iwalk_ad(jpadl,ipael,iwal,iwd)
            irw = iwalk_ad(jpad,ipae,iwar,iwd)
            call complete_sd_ar_ext_loop_g(ilw,irw,ilsegdownwei)
          end do
        end do
      end if
    end do
  end do

else

  call gsd_ext_sequence(3,iml,imr,lri)

  w0_old = One
  do iw0=1,mtype
    w0_sdplp = vplpnew_w0(iw0)
    if (logic_dh) w0_sdplp = vplp_w0(iw0)
    w0multi = w0_sdplp/w0_old
    w0_old = w0_sdplp
    do iiext=1,icnt_base
      value_lpext(iiext) = value_lpext(iiext)*w0multi
    end do
    ilpsta = nstaval(iw0)+1
    ilpend = nstaval(iw0)+nvalue(iw0)
    do iplp=ilpsta,ilpend
      if (logic_dh) then              !lp_head is in dbl_space
        ilw = lp_lwei(iplp)
        irw = lp_rwei(iplp)
        call complete_sd_ar_ext_loop(ilw,irw,ilsegdownwei)
      else                            !lp_head is in act_spa
        ihypos = jphy(iplp)
        ndim = ihy(ihypos)
        iwal0 = lpnew_lwei(iplp)
        iwar0 = lpnew_rwei(iplp)
        do in_=1,ndim
          iwal = iwal0+ihyl(ihypos+in_)
          iwar = iwar0+ihy(ihypos+in_)
          do iwd=0,iwuplwei-1
            ilw = iwalk_ad(jpadl,ipael,iwal,iwd)
            irw = iwalk_ad(jpad,ipae,iwar,iwd)
            call complete_sd_ar_ext_loop(ilw,irw,ilsegdownwei)
          end do
        end do
      end if
    end do
  end do
end if

end subroutine ar_td_ext_rest
