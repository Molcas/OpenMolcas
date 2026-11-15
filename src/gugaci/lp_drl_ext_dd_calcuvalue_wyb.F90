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

subroutine lp_drl_ext_dd_calcuvalue_wyb(lri,iml,nlp_value)

use Index_Functions, only: nTri_Elem
use gugaci_global, only: ibsm_ext, iesm_ext, int_dd_drl, intind_abkk, logic_g49b, nlsm_ext, norb_number, value_lpext, vint_ci, &
                         voint, w0_plp, w0gdd, w1_plp, w1gdd
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: lri, iml
integer(kind=iwp), intent(out) :: nlp_value
integer(kind=iwp) :: i, iaend, iasta, intpos, intpos0, ira, ivalue, jvalue, lra, mloop, nliml
real(kind=wp) :: w0lp, w1lp

w0lp = w0_plp*w0gdd
w1lp = w1_plp*w1gdd
nliml = nlsm_ext(iml)
iasta = ibsm_ext(iml)
iaend = iesm_ext(iml)
intpos0 = intind_abkk(lri)
ivalue = 0
jvalue = 0
if (logic_g49b) then
  do ira=iasta,iaend
    ivalue = ivalue+1
    lra = norb_number(ira)
    value_lpext(ivalue) = -w1lp*voint(lra,lri)
  end do
end if
mloop = nTri_Elem(nliml-1)
intpos = intpos0+int_dd_drl*2
ivalue = ivalue+int_dd_drl
do I=1,mloop
  ivalue = ivalue+1
  jvalue = ivalue+mloop
  value_lpext(ivalue) = w0lp*vint_ci(intpos+1)-w1lp*vint_ci(intpos)
  value_lpext(jvalue) = value_lpext(ivalue)
  intpos = intpos+2
end do
nlp_value = jvalue

end subroutine lp_drl_ext_dd_calcuvalue_wyb
