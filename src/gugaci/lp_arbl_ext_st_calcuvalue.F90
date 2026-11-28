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

subroutine lp_arbl_ext_st_calcuvalue(lri,lrj,nlp_value)

use gugaci_global, only: ibsm_ext, iesm_ext, intind_ijab, intind_ijcc, intspace_ijab, intspace_ijcc, ism_g1415, logic_g13, &
                         logic_g1415, logic_g2g4a, logic_g2g4b, ng_sm, ngw2, norb_ext, norb_frz, value_lpext, vint_ci, w0_plp, &
                         w0g13a, w0g14a, w0g15a, w0g2a, w0g2b, w0g36a, w0g36b, w0g4a, w0g4b, w1_plp, w1g14a, w1g15a, w1g2a, w1g2b, &
                         w1g36a, w1g36b, w1g4a, w1g4b
use Symmetry_Info, only: Mul
use Constants, only: Two
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: lri, lrj
integer(kind=iwp), intent(out) :: nlp_value
integer(kind=iwp) :: i, ia, iaend, iasta, ib, ibend, ibsta, ij, intpos, intpos13, intposia, intposib, intspace, isma, ismb, ivalue
real(kind=wp) :: valp, valuelpib, valuelptmp1, w0lp, w1lp, ww0lp, ww1lp

ivalue = 0
ij = lri-norb_frz+ngw2(lrj-norb_frz)
intpos = intind_ijcc(ij)
intspace = intspace_ijcc(ij)
!lmij = Mul(lsm_inn(lri),lsm_inn(lrj))
! G1415
if (logic_g1415) then

  w0lp = w0_plp*w0g14a
  w1lp = w1_plp*w1g14a
  ww0lp = w0_plp*w0g15a
  ww1lp = w1_plp*w1g15a

  valuelptmp1 = w0lp
  w0lp = w0lp-w1lp
  w1lp = -valuelptmp1*Two
  valuelptmp1 = ww0lp
  ww0lp = ww0lp-ww1lp
  ww1lp = -valuelptmp1*Two

  do ismb=1,ng_sm
    isma = Mul(ismb,ism_g1415)
    if (isma > ismb) cycle
    !lmab = Mul(isma,ismb)
    !if (lmab /= lmij) cycle
    ibsta = ibsm_ext(ismb)
    ibend = iesm_ext(ismb)
    iasta = ibsm_ext(isma)
    iaend = iesm_ext(isma)
    if (ismb == isma) ibsta = ibsta+1
    do ib=ibsta,ibend
      intposib = intpos+ib*2-2
      valuelpib = vint_ci(intposib)*w0lp+vint_ci(intposib+1)*w1lp
      do ia=iasta,min(iaend,ib-1)
        intposia = intpos+ia*2-2
        ivalue = ivalue+1
        valp = vint_ci(intposia)*ww0lp+vint_ci(intposia+1)*ww1lp
        value_lpext(ivalue) = valp+valuelpib
      end do
    end do
  end do
end if
! G13
if (logic_g13) then
  w0lp = w0g13a*w0_plp
  do ia=1,norb_ext
    intpos13 = intpos+ia*2-2
    ivalue = ivalue+1
    value_lpext(ivalue) = w0lp*(vint_ci(intpos13)-vint_ci(intpos13+1)*Two)
    intpos13 = intpos13+2
  end do
end if

intspace = intspace_ijab(ij)
! G2G4a
if (logic_g2g4a) then
  intpos = intind_ijab(ij)

  w0lp = w0_plp*w0g2a
  w1lp = w1_plp*w1g2a
  ww0lp = w0_plp*w0g4a
  ww1lp = w1_plp*w1g4a

  valuelptmp1 = w0lp
  w0lp = w0lp-w1lp
  w1lp = -valuelptmp1*Two
  valuelptmp1 = ww0lp
  ww0lp = ww0lp-ww1lp
  ww1lp = -valuelptmp1*Two

  do i=1,intspace
    ivalue = ivalue+2
    ! ArBl -- B^lA^r =12
    value_lpext(ivalue-1) = vint_ci(intpos+2)*w0lp+vint_ci(intpos)*w1lp
    ! ArBl -- B^rA^l =11
    value_lpext(ivalue) = vint_ci(intpos+1)*ww0lp+vint_ci(intpos)*ww1lp
    intpos = intpos+3
  end do
else
  ! G2G4b
  if (logic_g2g4b) then
    intpos = intind_ijab(ij)
    w0lp = w0_plp*w0g2b
    w1lp = w1_plp*w1g2b
    ww0lp = w0_plp*w0g4b
    ww1lp = w1_plp*w1g4b

    valuelptmp1 = w0lp
    w0lp = w0lp-w1lp
    w1lp = -valuelptmp1*Two
    valuelptmp1 = ww0lp
    ww0lp = ww0lp-ww1lp
    ww1lp = -valuelptmp1*Two

    do i=1,intspace
      ivalue = ivalue+2
      ! ArBl -- B^lA^r =12
      value_lpext(ivalue-1) = vint_ci(intpos+2)*ww0lp+vint_ci(intpos)*ww1lp
      ! ArBl -- B^rA^l =11
      value_lpext(ivalue) = vint_ci(intpos+1)*w0lp+vint_ci(intpos)*w1lp
      intpos = intpos+3
    end do
  end if

end if
! G36a
intpos = intind_ijab(ij)
w0lp = w0_plp*w0g36a
w1lp = w1_plp*w1g36a
valuelptmp1 = w0lp
w0lp = w0lp-w1lp
w1lp = -valuelptmp1*Two
do i=1,intspace
  ivalue = ivalue+1
  ! ArBl -- B^lA^r =12
  value_lpext(ivalue) = vint_ci(intpos+2)*w0lp+vint_ci(intpos)*w1lp
  intpos = intpos+3
end do
! G36b
intpos = intind_ijab(ij)
w0lp = w0_plp*w0g36b
w1lp = w1_plp*w1g36b
valuelptmp1 = w0lp
w0lp = w0lp-w1lp
w1lp = -valuelptmp1*Two
do i=1,intspace
  ivalue = ivalue+1
  ! ArBl -- B^rA^l =11
  value_lpext(ivalue) = vint_ci(intpos+1)*w0lp+vint_ci(intpos)*w1lp
  intpos = intpos+3
end do
nlp_value = ivalue

end subroutine lp_arbl_ext_st_calcuvalue
