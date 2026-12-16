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

subroutine lp_drl_ext_dd_calcuvalue_G(lri,iml,nlp_value)

use Index_Functions, only: nTri_Elem
use gugaci_global, only: ibsm_ext, iesm_ext, index_lpext, index_lpext1, int_dd_drl, logic_g49b, nlsm_ext, norb_number, &
                         value_lpext, value_lpext1, w0_plp, w0gdd, w1_plp, w1gdd
use Constants, only: Two
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: lri, iml
integer(kind=iwp), intent(out) :: nlp_value
integer(kind=iwp) :: iaend, iasta, ira, irb, ivalue, jvalue, lra, lrb, mloop, nliml, nxo
real(kind=wp) :: w0lp, w1lp

w0lp = w0_plp*w0gdd
w1lp = w1_plp*w1gdd
nliml = nlsm_ext(iml)
iasta = ibsm_ext(iml)
iaend = iesm_ext(iml)

ivalue = 0
if (logic_g49b) then
  do ira=iasta,iaend
    lra = norb_number(ira)
    ivalue = ivalue+1
    call TRANS_IJKL_INTPOS(lra,LRI,lra,LRI,NXO)
    index_lpext(ivalue) = NXO
    value_lpext(ivalue) = -w1lp*Two
    index_lpext1(ivalue) = 0
  end do
end if
mloop = nTri_Elem(nliml-1)

ivalue = ivalue+int_dd_drl
jvalue = 0
do irb=iasta,iaend
  lrb = norb_number(irb)
  do ira=iasta,irb-1
    lra = norb_number(ira)
    ivalue = ivalue+1
    jvalue = ivalue+mloop
    call TRANS_IJKL_INTPOS(lra,LRI,lrb,LRI,NXO)
    index_lpext(ivalue) = NXO
    value_lpext(ivalue) = w0lp-w1lp
    index_lpext(jvalue) = index_lpext(ivalue)
    value_lpext(jvalue) = value_lpext(ivalue)

    call TRANS_IJKL_INTPOS(lra,lrb,LRI,LRI,NXO)
    index_lpext1(ivalue) = NXO
    value_lpext1(ivalue) = -Two*w0lp
    index_lpext1(jvalue) = index_lpext1(ivalue)
    value_lpext1(jvalue) = value_lpext1(ivalue)
  end do
end do
nlp_value = jvalue

end subroutine lp_drl_ext_dd_calcuvalue_G
