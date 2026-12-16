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

subroutine ar_bl_ext_tt(lri,lrj,nk)

use gugaci_global, only: ihy, ihyl, ilsegdownwei, iml, imr, ipae, ipael, irsegdownwei, iseg_downwei, jpad, jpad_upwei, jpadl, &
                         jphy, logic_dh, logic_g1415, logic_g34b, logic_g35b, logic_g36b, logic_grad, lp_lwei, lp_rwei, &
                         lpnew_lwei, lpnew_rwei, mtype, ndim, nstaval, nvalue, vplp_w0, vplp_w1, vplpnew_w0, vplpnew_w1, w0_plp, &
                         w1_plp
use Symmetry_Info, only: Mul
use Definitions, only: iwp

implicit none
integer(kind=iwp), intent(in) :: lri, lrj, nk
integer(kind=iwp) :: ihypos, ilpend, ilpsta, ilw, imlr, in_, iplp, irw, iw0, iwal, iwal0, iwar, iwar0, iwd, iwuplwei, nlp_value
integer(kind=iwp), external :: iwalk_ad

iwuplwei = jpad_upwei(jpadl)
ilsegdownwei = iseg_downwei(ipael)
irsegdownwei = iseg_downwei(ipae)
imlr = Mul(iml,imr)
if (imlr == 1) then
  logic_g1415 = .true.
  logic_g36b = .true.
  logic_g35b = .true.
  logic_g34b = .true.
end if
do iw0=1,mtype
  w0_plp = vplpnew_w0(iw0)
  w1_plp = vplpnew_w1(iw0)
  if (logic_dh) w0_plp = vplp_w0(iw0)
  if (logic_dh) w1_plp = vplp_w1(iw0)

  if (logic_grad) then
    call lp_arbl_ext_st_calcuvalue_g(lri,lrj,nlp_value)
    ilpsta = nstaval(iw0)*nk+1
    ilpend = (nstaval(iw0)+nvalue(iw0))*nk
    do iplp=ilpsta,ilpend
      if (logic_dh) then                    !lp_head is in dbl_space
        ilw = lp_lwei(iplp)
        irw = lp_rwei(iplp)
        call inn_ext_tt_loop_unpack_g(ilw,irw)
      else                                  !lp_head is in act_spa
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
            call inn_ext_tt_loop_unpack_g(ilw,irw)
          end do
        end do
      end if
    end do
  else
    call lp_arbl_ext_st_calcuvalue(lri,lrj,nlp_value)
    ilpsta = nstaval(iw0)*nk+1
    ilpend = (nstaval(iw0)+nvalue(iw0))*nk
    do iplp=ilpsta,ilpend
      if (logic_dh) then                    !lp_head is in dbl_space
        ilw = lp_lwei(iplp)
        irw = lp_rwei(iplp)
        call inn_ext_tt_loop_unpack(ilw,irw)
      else                                  !lp_head is in act_spa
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
            call inn_ext_tt_loop_unpack(ilw,irw)
          end do
        end do
      end if
    end do

  end if
end do

end subroutine ar_bl_ext_tt
