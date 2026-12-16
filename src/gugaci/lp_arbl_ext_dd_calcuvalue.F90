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

subroutine lp_arbl_ext_dd_calcuvalue(lri,lrj,iml,imr,nlp_value)

use Index_Functions, only: nTri_Elem
use gugaci_global, only: ibsm_ext, int_dd_drl, intind_ijab, intind_ijcc, logic_g49a, logic_g49b, logic_g50, ngw2, nlsm_ext, &
                         norb_frz, value_lpext, vint_ci, w0_plp, w0gdd, w1_plp, w1gdd
use Constants, only: Two
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: lri, lrj, iml, imr
integer(kind=iwp), intent(out) :: nlp_value
integer(kind=iwp) :: i, ij, intentry, intoffset, intpos, ivalue, mcloop, nlbf, nliml, nlimr
real(kind=wp) :: valuetmp1, w0lp, w1lp

ij = lri-norb_frz+ngw2(lrj-norb_frz)
nliml = nlsm_ext(iml)
nlbf = ibsm_ext(iml)-1
intoffset = 2*nlbf
nlimr = nlsm_ext(imr)
w0lp = w0_plp*w0gdd
w1lp = w1_plp*w1gdd
valuetmp1 = w0lp
w0lp = w0lp-w1lp
w1lp = -valuetmp1*Two
ivalue = 0
! G50
if (logic_g50) then
  intentry = intind_ijcc(ij)

  mcloop = nliml
  intpos = intentry+intoffset
  do I=1,mcloop
    ivalue = ivalue+1
    value_lpext(ivalue) = vint_ci(intpos)*w0lp+vint_ci(intpos+1)*w1lp
    intpos = intpos+2
  end do
end if

intentry = intind_ijab(ij)
mcloop = nliml*nlimr
if (iml == imr) mcloop = nTri_Elem(nliml-1)
intpos = intentry
ivalue = ivalue
intoffset = int_dd_drl*3
intpos = intentry+intoffset
ivalue = ivalue+int_dd_drl
if (logic_g49a) then
  ! G49a:Bl_Ar  line=12
  do i=1,mcloop
    ivalue = ivalue+1
    value_lpext(ivalue) = vint_ci(intpos+2)*w0lp+vint_ci(intpos)*w1lp
    intpos = intpos+3
  end do
end if
! G49b:Br_Al  line=11
intpos = intentry+intoffset
if (logic_g49b) then
  do i=1,mcloop
    ivalue = ivalue+1
    value_lpext(ivalue) = vint_ci(intpos+1)*w0lp+vint_ci(intpos)*w1lp
    intpos = intpos+3
  end do
end if
nlp_value = ivalue

end subroutine lp_arbl_ext_dd_calcuvalue
