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

subroutine lp_drl_ext_TS_calcuvalue(lri,nlp_value)

use gugaci_global, only: ibsm_ext, iesm_ext, intind_abkk, intspace_abkk, ism_g1415, logic_g1415, logic_g2g4a, ng_sm, norb_number, &
                         value_lpext, vint_ci, voint, w0_plp, w0g2a, w0g36a, w1_plp, w1g14a, w1g2a, w1g36a
use Symmetry_Info, only: Mul
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: lri
integer(kind=iwp), intent(out) :: nlp_value
integer(kind=iwp) :: i, ia, iaend, iasta, ib, ibend, ibsta, intpos, intspace, isma, ismb, ivalue, lra, lrb
real(kind=wp) :: w0lp, w1lp

intpos = intind_abkk(lri)
intspace = intspace_abkk(lri)
ivalue = 0
! G1415
if (logic_g1415) then

  w1lp = w1_plp*w1g14a

  do ismb=1,ng_sm
    isma = Mul(ismb,ism_g1415)
    if (isma > ismb) cycle
    ibsta = ibsm_ext(ismb)
    ibend = iesm_ext(ismb)
    iasta = ibsm_ext(isma)
    iaend = iesm_ext(isma)
    if (ismb == isma) ibsta = ibsta+1
    do ib=ibsta,ibend
      lrb = norb_number(ib)
      do ia=iasta,min(iaend,ib-1)
        lra = norb_number(ia)
        ivalue = ivalue+1
        !value_lpext(ivalue) = vint_ci(intposia)*ww0lp+vint_ci(intposia+1)*ww1lp+valuelpib
        ! OK,only for Spin=0
        value_lpext(ivalue) = (voint(lra,lri)-voint(lrb,lri))*w1lp
      end do
    end do
  end do
end if

! G2G4b
if (logic_g2g4a) then
  w0lp = w0_plp*w0g2a
  w1lp = w1_plp*w1g2a

  !valuelptmp1 = w0lp
  !w0lp = w0lp-w1lp
  !w1lp = -valuelptmp1*Two
  !valuelptmp1 = ww0lp
  !ww0lp = ww0lp-ww1lp
  !ww1lp = -valuelptmp1*Two

  do i=1,intspace
    ivalue = ivalue+2
    ! Drl -- B^rA^l =4_2
    value_lpext(ivalue) = w1lp*vint_ci(intpos)
    ! Drl -- B^lA^r =4_3
    value_lpext(ivalue-1) = -value_lpext(ivalue)
    intpos = intpos+2
  end do
end if

intpos = intind_abkk(lri)
w0lp = w0_plp*w0g36a
w1lp = w1_plp*w1g36a

do I=1,intspace
  ivalue = ivalue+1
  value_lpext(ivalue) = vint_ci(intpos+1)*w0lp-vint_ci(intpos)*w1lp
  intpos = intpos+2
end do
nlp_value = ivalue

end subroutine lp_drl_ext_TS_calcuvalue
