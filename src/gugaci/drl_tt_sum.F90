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

subroutine drl_tt_sum(lri,lrj)

use gugaci_global, only: ildownwei_segdd, ilsegdownwei, ipae, ipael, irdownwei_segdd, irsegdownwei, iseg_downwei, logic_grad, &
                         lp_lwei, lp_rwei, mtype, norb_dz, nstaval, nvalue, value_lpext, value_lpext1, vplp_w0, w0_plp
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: lri, lrj
integer(kind=iwp) :: iiext, ilpend, ilpsta, ilw, iplp, irw, iw0, lrk, n1415, nlp_value
real(kind=wp) :: w0_old, w0multi
real(kind=wp), parameter :: crl = 1.0e-8_wp

!logic_g1415 = .false.
!logic_g2g4b = .false.
!logic_g36b = .false.
!logic_g35b = .false.
!logic_g34b = .false.
!write(nf2,*) 'drl_tt_sum'
if (logic_grad) then
  do lrk=1,norb_dz
    if (lri == lrk) cycle
    if (lrj == lrk) cycle
    ilsegdownwei = iseg_downwei(ipael)
    irsegdownwei = iseg_downwei(ipae)
    ildownwei_segdd = iseg_downwei(ipael)
    irdownwei_segdd = iseg_downwei(ipae)
    w0_plp = vplp_w0(1)
    call lp_drl_sum_tt_calcuvalue_g(lrk,n1415,nlp_value)
    w0_old = w0_plp
    do iw0=1,mtype
      if (iw0 /= 1) then
        w0_plp = vplp_w0(iw0)
        if (abs(w0_plp) < crl) cycle
        w0multi = w0_plp/w0_old
        w0_old = w0_plp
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
        call inn_ext_tt_drl_loop_unpack_g(ilw,irw,n1415)
      end do
    end do
  end do

else
  ilsegdownwei = iseg_downwei(ipael)
  irsegdownwei = iseg_downwei(ipae)
  ildownwei_segdd = iseg_downwei(ipael)
  irdownwei_segdd = iseg_downwei(ipae)
  w0_plp = vplp_w0(1)
  call lp_drl_sum_tt_calcuvalue(lri,lrj,n1415,nlp_value)
  w0_old = w0_plp
  do iw0=1,mtype
    if (iw0 /= 1) then
      w0_plp = vplp_w0(iw0)
      if (abs(w0_plp) < crl) cycle
      w0multi = w0_plp/w0_old
      w0_old = w0_plp
      do iiext=1,nlp_value
        value_lpext(iiext) = value_lpext(iiext)*w0multi
      end do
      !call lp_drl_sum_tt_calcuvalue(lri,lrj,n1415,nlp_value)
    end if
    ilpsta = nstaval(iw0)+1
    ilpend = nstaval(iw0)+nvalue(iw0)
    do iplp=ilpsta,ilpend
      ilw = lp_lwei(iplp)
      irw = lp_rwei(iplp)
      call inn_ext_tt_drl_loop_unpack(ilw,irw,n1415)
    end do
  end do
end if

end subroutine drl_tt_sum
