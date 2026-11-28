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

subroutine drl_br_sum_al_new(lin,lrp,lrq,lri)   !to be revised

use gugaci_global, only: ilsegdownwei, ipae, ipael, irsegdownwei, iseg_downwei, logic_grad, lp_lwei, lp_rwei, lsm_inn, mtype, &
                         norb_dz, nstaval, nvalue, value_lpext, value_lpext1, vplp_w0, w0_sdplp
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: lin, lrp, lrq, lri
integer(kind=iwp) :: iiext, ilpend, ilpsta, ilw, iplp, irw, isma, iw0, lrk, nlp_value
real(kind=wp) :: w0_sdold, w0multi
real(kind=wp), parameter :: crl = 1.0e-8_wp

if (logic_grad) then
  do lrk=1,norb_dz
    if (lrp == lrk) cycle
    if (lrq == lrk) cycle
    ilsegdownwei = iseg_downwei(ipae)
    irsegdownwei = iseg_downwei(ipael)
    isma = lsm_inn(lri)
    w0_sdplp = vplp_w0(1)
    call lp8_drlbr_sum_calcuvalue_g(lri,lrk,isma,nlp_value)
    w0_sdold = w0_sdplp
    do iw0=1,mtype
      if (iw0 /= 1) then
        w0_sdplp = vplp_w0(iw0)
        if (abs(w0_sdplp) < crl) cycle
        w0multi = w0_sdplp/w0_sdold
        w0_sdold = w0_sdplp
        do iiext=1,nlp_value
          value_lpext(iiext) = value_lpext(iiext)*w0multi
          value_lpext1(iiext) = value_lpext1(iiext)*w0multi
        end do
      end if
      ilpsta = nstaval(iw0)+1
      ilpend = nstaval(iw0)+nvalue(iw0)
      do iplp=ilpsta,ilpend
        ilw = lp_lwei(iplp)
        irw = lp_rwei(iplp)
        if (lin == 7) call gsd_sequence_extspace_g(irw,ilw)
        if (lin == 14) call gtd_sequence_extspace_g(irw,ilw)
        if (lin == 26) call gdv_sequence_extspace_g(irw,ilw)
      end do
    end do
  end do

else
  ilsegdownwei = iseg_downwei(ipae)
  irsegdownwei = iseg_downwei(ipael)
  isma = lsm_inn(lri)
  w0_sdplp = vplp_w0(1)
  call lp8_drlbr_sum_calcuvalue_wyb(lri,lrp,lrq,isma,nlp_value)
  w0_sdold = w0_sdplp
  do iw0=1,mtype
    if (iw0 /= 1) then
      w0_sdplp = vplp_w0(iw0)
      if (abs(w0_sdplp) < crl) cycle
      w0multi = w0_sdplp/w0_sdold
      w0_sdold = w0_sdplp
      do iiext=1,nlp_value
        value_lpext(iiext) = value_lpext(iiext)*w0multi
      end do
    end if
    ilpsta = nstaval(iw0)+1
    ilpend = nstaval(iw0)+nvalue(iw0)
    do iplp=ilpsta,ilpend
      ilw = lp_lwei(iplp)
      irw = lp_rwei(iplp)
      if (lin == 7) call gsd_sequence_extspace(irw,ilw)
      if (lin == 14) call gtd_sequence_extspace(irw,ilw)
      if (lin == 26) call gdv_sequence_extspace(irw,ilw)
    end do
  end do
end if

end subroutine drl_br_sum_al_new
