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

subroutine drl_dd_ext(lri)

use gugaci_global, only: ihy, ihyl, ildownwei_segdd, iml, ipae, ipael, irdownwei_segdd, iseg_downwei, jpad, jpad_upwei, jpadl, &
                         jphy, logic_dh, logic_g49b, logic_grad, lp_lwei, lp_rwei, lpnew_lwei, lpnew_rwei, mtype, ndim, nstaval, &
                         nvalue, vplp_w0, vplp_w1, vplpnew_w0, vplpnew_w1, w0_plp, w1_plp
use Definitions, only: iwp

implicit none
integer(kind=iwp), intent(in) :: lri
integer(kind=iwp) :: ihypos, ilpend, ilpsta, ilw, in_, iplp, irw, iw0, iwal, iwal0, iwar, iwar0, iwd, iwuplwei, nlp_value
integer(kind=iwp), external :: iwalk_ad

iwuplwei = jpad_upwei(jpadl)
ildownwei_segdd = iseg_downwei(ipael)
irdownwei_segdd = iseg_downwei(ipae)

do iw0=1,mtype
  w0_plp = vplpnew_w0(iw0)
  w1_plp = vplpnew_w1(iw0)
  if (logic_dh) w0_plp = vplp_w0(iw0)
  if (logic_dh) w1_plp = vplp_w1(iw0)
  ilpsta = nstaval(iw0)+1
  ilpend = nstaval(iw0)+nvalue(iw0)
  do iplp=ilpsta,ilpend
    ilw = lp_lwei(iplp)
    irw = lp_rwei(iplp)
    logic_g49b = .false.
    if (ilw /= irw) logic_g49b = .true.

    if (logic_grad) then
      !call lp_drl_ext_dd_calcuvalue_g(lri,iml,nlp_value)
      if (logic_dh) then                      !lp_head is in dbl_spa
        ilw = lp_lwei(iplp)
        irw = lp_rwei(iplp)
        logic_g49b = .false.
        if (ilw /= irw) logic_g49b = .true.
        call lp_drl_ext_dd_calcuvalue_g(lri,iml,nlp_value)
        call inn_ext_dd_loop_unpack_g(ilw,irw)
      else                                    !lp_head is in act_spa
        ihypos = jphy(iplp)
        ndim = ihy(ihypos)
        iwal0 = lpnew_lwei(iplp)
        iwar0 = lpnew_rwei(iplp)
        logic_g49b = .false.
        if (iwal0 /= iwar0) logic_g49b = .true.
        call lp_drl_ext_dd_calcuvalue_g(lri,iml,nlp_value)
        do in_=1,ndim
          iwal = iwal0+ihyl(ihypos+in_)
          iwar = iwar0+ihy(ihypos+in_)
          do iwd=0,iwuplwei-1
            ilw = iwalk_ad(jpadl,ipael,iwal,iwd)
            irw = iwalk_ad(jpad,ipae,iwar,iwd)
            call inn_ext_dd_loop_unpack_g(ilw,irw)
          end do
        end do
      end if
    else
      !call lp_drl_ext_dd_calcuvalue_wyb(lri,iml,nlp_value)
      if (logic_dh) then                      !lp_head is in dbl_spa
        ilw = lp_lwei(iplp)
        irw = lp_rwei(iplp)
        logic_g49b = .false.
        if (ilw /= irw) logic_g49b = .true.
        call lp_drl_ext_dd_calcuvalue_wyb(lri,iml,nlp_value)
        call inn_ext_dd_loop_unpack(ilw,irw)
      else                                    !lp_head is in act_spa
        ihypos = jphy(iplp)
        ndim = ihy(ihypos)
        iwal0 = lpnew_lwei(iplp)
        iwar0 = lpnew_rwei(iplp)
        logic_g49b = .false.
        if (iwal0 /= iwar0) logic_g49b = .true.
        call lp_drl_ext_dd_calcuvalue_wyb(lri,iml,nlp_value)
        do in_=1,ndim
          iwal = iwal0+ihyl(ihypos+in_)
          iwar = iwar0+ihy(ihypos+in_)
          do iwd=0,iwuplwei-1
            ilw = iwalk_ad(jpadl,ipael,iwal,iwd)
            irw = iwalk_ad(jpad,ipae,iwar,iwd)
            call inn_ext_dd_loop_unpack(ilw,irw)
          end do
        end do
      end if
    end if
  end do
end do

end subroutine drl_dd_ext
