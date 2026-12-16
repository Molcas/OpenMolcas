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

subroutine drl_br_ext_al_new(lin,lrk,lri)   !to be revised

use gugaci_global, only: ihy, ihyl, ilsegdownwei, ipae, ipael, irsegdownwei, iseg_downwei, jpad, jpad_upwei, jpadl, jphy, jphyl, &
                         log_prod, logic_dh, logic_grad, lp_lwei, lp_rwei, lpnew_head, lpnew_lwei, lpnew_rwei, lsm_inn, mtype, &
                         ndim, nstaval, nvalue, vplp_w0, vplp_w1, vplpnew_w0, vplpnew_w1, w0_sdplp
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: lin, lrk, lri
integer(kind=iwp) :: ihypos, ihyposl, ihyposr, ilpend, ilpsta, ilw, in_, iplp, irw, isma, iw0, iwal, iwal0, iwar, iwar0, iwd, &
                     iwuplwei, lphead, nlp_value
real(kind=wp), parameter :: crl = 1.0e-8_wp
integer(kind=iwp), external :: iwalk_ad

iwuplwei = jpad_upwei(jpad)
ilsegdownwei = iseg_downwei(ipae)
irsegdownwei = iseg_downwei(ipael)
isma = lsm_inn(lri)

do iw0=1,mtype
  w0_sdplp = vplpnew_w0(iw0)-vplpnew_w1(iw0)
  if (logic_dh) w0_sdplp = vplp_w0(iw0)-vplp_w1(iw0)
  if (abs(w0_sdplp) < crl) cycle
  if (logic_grad) then
    call lp678_ext_calcuvalue_g(lri,lrk,isma,nlp_value)
    ilpsta = nstaval(iw0)+1
    ilpend = nstaval(iw0)+nvalue(iw0)
    do iplp=ilpsta,ilpend
      if (logic_dh) then
        ilw = lp_lwei(iplp)
        irw = lp_rwei(iplp)
        if (lin == 7) call gsd_sequence_extspace_g(irw,ilw)
        if (lin == 14) call gtd_sequence_extspace_g(irw,ilw)
        if (lin == 26) call gdv_sequence_extspace_g(irw,ilw)
      else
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
            if (lin == 7) call gsd_sequence_extspace_g(irw,ilw)
            if (lin == 14) call gtd_sequence_extspace_g(irw,ilw)
            if (lin == 26) call gdv_sequence_extspace_g(irw,ilw)
          end do
        end do
      end if
    end do

  else
    call lp678_ext_wyb_calcuvalue(lri,lrk,isma,nlp_value)
    ilpsta = nstaval(iw0)+1
    ilpend = nstaval(iw0)+nvalue(iw0)
    do iplp=ilpsta,ilpend
      if (logic_dh) then
        ilw = lp_lwei(iplp)
        irw = lp_rwei(iplp)
        if (lin == 7) call gsd_sequence_extspace(irw,ilw)
        if (lin == 14) call gtd_sequence_extspace(irw,ilw)
        if (lin == 26) call gdv_sequence_extspace(irw,ilw)
      else
        if (log_prod == 3) then
          lphead = lpnew_head(iplp)
          ihyposl = jphyl(lphead)
          ihyposr = jphy(lphead)
          ndim = ihyl(ihyposl)
        else
          ihyposl = jphy(iplp)
          ihyposr = ihyposl
          ndim = ihy(ihyposl)
        end if
        iwal0 = lpnew_lwei(iplp)
        iwar0 = lpnew_rwei(iplp)
        do in_=1,ndim
          iwal = iwal0+ihyl(ihyposl+in_)
          iwar = iwar0+ihy(ihyposr+in_)
          do iwd=0,iwuplwei-1
            ilw = iwalk_ad(jpadl,ipael,iwal,iwd)
            irw = iwalk_ad(jpad,ipae,iwar,iwd)
            if (lin == 7) call gsd_sequence_extspace(irw,ilw)
            if (lin == 14) call gtd_sequence_extspace(irw,ilw)
            if (lin == 26) call gdv_sequence_extspace(irw,ilw)
          end do
        end do
      end if
    end do
  end if
end do

end subroutine drl_br_ext_al_new
