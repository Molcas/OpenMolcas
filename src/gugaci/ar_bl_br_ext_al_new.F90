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

subroutine ar_bl_br_ext_al_new(lin,intentry,isma,nk)

use gugaci_global, only: ihy, ihyl, ilsegdownwei, ipae, ipael, irsegdownwei, iseg_downwei, jpad, jpad_upwei, jpadl, jphy, jphyl, &
                         log_prod, logic_dh, logic_grad, lp_lwei, lp_rwei, lpnew_head, lpnew_lwei, lpnew_rwei, mtype, ndim, &
                         nstaval, nvalue, vplp_w0, vplp_w1, vplpnew_w0, vplpnew_w1, w0_sdplp, w1_sdplp
use Definitions, only: iwp

implicit none
integer(kind=iwp), intent(in) :: lin, intentry, isma, nk
integer(kind=iwp) :: ihypos, ihyposl, ihyposr, ilpend, ilpsta, ilw, in_, iplp, irw, iw0, iwal, iwal0, iwar, iwar0, iwd, iwuplwei, &
                     lphead, nlp_value
integer(kind=iwp), external :: iwalk_ad

!if ((lin == 14) .and. (intentry == 15195) .and. (isma == 1) .and. (jpad == 20) .and. (jpad == jpadl)) write(u6,*) 'bbs_tmp'

iwuplwei = jpad_upwei(jpad)
ilsegdownwei = iseg_downwei(ipae)
irsegdownwei = iseg_downwei(ipael)
do iw0=1,mtype
  w0_sdplp = vplpnew_w0(iw0)
  w1_sdplp = vplpnew_w1(iw0)
  if (logic_dh) w0_sdplp = vplp_w0(iw0)
  if (logic_dh) w1_sdplp = vplp_w1(iw0)

  if (logic_grad) then
    call lp11_arblbr_ext_calcuvalue_g(intentry,isma,nlp_value)
    ilpsta = nstaval(iw0)*nk+1
    ilpend = (nstaval(iw0)+nvalue(iw0))*nk
    do iplp=ilpsta,ilpend
      if (logic_dh) then                     !lp_head is in dbl_spa
        ilw = lp_lwei(iplp)
        irw = lp_rwei(iplp)
        if (lin == 7) call gsd_sequence_extspace_g(irw,ilw)
        if (lin == 14) call gtd_sequence_extspace_g(irw,ilw)
        if (lin == 26) call gdv_sequence_extspace_g(irw,ilw)
      else                                   !lp_head is in act_s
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
    call lp11_arblbr_ext_calcuvalue(intentry,isma,nlp_value)
    ilpsta = nstaval(iw0)*nk+1
    ilpend = (nstaval(iw0)+nvalue(iw0))*nk
    do iplp=ilpsta,ilpend
      if (logic_dh) then                     !lp_head is in dbl_spa
        ilw = lp_lwei(iplp)
        irw = lp_rwei(iplp)
        if (lin == 7) call gsd_sequence_extspace(irw,ilw)
        if (lin == 14) call gtd_sequence_extspace(irw,ilw)
        if (lin == 26) call gdv_sequence_extspace(irw,ilw)
      else                                   !lp_head is in act_s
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

end subroutine ar_bl_br_ext_al_new
