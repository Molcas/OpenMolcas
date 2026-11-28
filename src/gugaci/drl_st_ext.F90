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

subroutine drl_st_ext(lri)

use gugaci_global, only: ihy, ihyl, ildownwei_segdd, ilsegdownwei, ipae, ipael, irdownwei_segdd, irsegdownwei, iseg_downwei, jpad, &
                         jpad_upwei, jpadl, jphy, logic_dh, logic_grad, lp_lwei, lp_rwei, lpnew_lwei, lpnew_rwei, mtype, ndim, &
                         nstaval, nvalue, value_lpext, value_lpext1, vplp_w1, vplpnew_w1, w1_plp
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: lri
integer(kind=iwp) :: ihypos, iiext, ilpend, ilpsta, ilw, in_, iplp, irw, iw0, iwal, iwal0, iwar, iwar0, iwd, iwuplwei, nlp_value
real(kind=wp) :: w1_old, w1multi
real(kind=wp), parameter :: crl = 1.0e-8_wp
integer(kind=iwp), external :: iwalk_ad

iwuplwei = jpad_upwei(jpadl)
ilsegdownwei = iseg_downwei(ipael)
irsegdownwei = iseg_downwei(ipae)
ildownwei_segdd = iseg_downwei(ipael)
irdownwei_segdd = iseg_downwei(ipae)
!logic_g1415 = .false.
!logic_g34b = .false.
!logic_g35b = .false.
!logic_g36b = .false.

w1_plp = vplpnew_w1(1)
if (logic_dh) w1_plp = vplp_w1(1)

if (logic_grad) then
  call lp_drl_ext_st_calcuvalue_g(lri,nlp_value)
  w1_old = w1_plp
  do iw0=1,mtype
    if (iw0 /= 1) then
      w1_plp = vplpnew_w1(iw0)
      if (logic_dh) w1_plp = vplp_w1(iw0)
      if (abs(w1_plp) < crl) cycle
      w1multi = w1_plp/w1_old
      w1_old = w1_plp

      do iiext=1,nlp_value
        value_lpext(iiext) = value_lpext(iiext)*w1multi
        value_lpext1(iiext) = value_lpext1(iiext)*w1multi
      end do
    end if
    ilpsta = nstaval(iw0)+1
    ilpend = nstaval(iw0)+nvalue(iw0)
    do iplp=ilpsta,ilpend

      if (logic_dh) then                    !lp_head is in dbl_space
        ilw = lp_lwei(iplp)
        irw = lp_rwei(iplp)
        call inn_ext_st_drl_loop_unpack_g(ilw,irw)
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
            call inn_ext_st_drl_loop_unpack_g(ilw,irw)
          end do
        end do
      end if
    end do
  end do

else
  call lp_drl_ext_st_calcuvalue(lri,nlp_value)
  w1_old = w1_plp
  do iw0=1,mtype
    if (iw0 /= 1) then
      w1_plp = vplpnew_w1(iw0)
      if (logic_dh) w1_plp = vplp_w1(iw0)
      if (abs(w1_plp) < crl) cycle
      w1multi = w1_plp/w1_old
      w1_old = w1_plp
      !call calcu_drl2_value_wyb(1,lri,lrj)
      !call lp_drl_ext_st_calcuvalue(lri,nlp_value)
      do iiext=1,nlp_value
        value_lpext(iiext) = value_lpext(iiext)*w1multi
      end do
    end if
    ilpsta = nstaval(iw0)+1
    ilpend = nstaval(iw0)+nvalue(iw0)
    do iplp=ilpsta,ilpend
      !write(u6,*) '      calcuvalue_w',intentry

      if (logic_dh) then                    !lp_head is in dbl_space
        ilw = lp_lwei(iplp)
        irw = lp_rwei(iplp)
        call inn_ext_st_drl_loop_unpack(ilw,irw)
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
            call inn_ext_st_drl_loop_unpack(ilw,irw)
          end do
        end do
      end if
    end do
  end do

end if

end subroutine drl_st_ext
