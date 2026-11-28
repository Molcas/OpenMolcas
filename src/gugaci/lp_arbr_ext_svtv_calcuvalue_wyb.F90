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

subroutine lp_arbr_ext_svtv_calcuvalue_wyb(lri,lrj,nlp_value)

use gugaci_global, only: intind_ijab, intind_ijcc, intspace_ijab, intspace_ijcc, logic_g13, ngw2, norb_frz, value_lpext, vint_ci, &
                         w0_plp, w0g13a, w0g36a, w1_plp, w1g36a
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: lri, lrj
integer(kind=iwp), intent(out) :: nlp_value
integer(kind=iwp) :: i, ij, intentry, intpos, intspace, ivalue
real(kind=wp) :: valuelptmp1, w0lp, w1lp

ij = lri-norb_frz+ngw2(lrj-norb_frz)
intentry = intind_ijab(ij)
intspace = intspace_ijab(ij)
ivalue = 0
intpos = intentry
! G36a
w0lp = w0_plp*w0g36a
w1lp = w1_plp*w1g36a
valuelptmp1 = w0lp
w0lp = w0lp-w1lp
w1lp = valuelptmp1+w1lp
! ArBr -- B^rA^r =10
do i=1,intspace
  ivalue = ivalue+1
  value_lpext(ivalue) = vint_ci(intpos+2)*w0lp+vint_ci(intpos+1)*w1lp
  intpos = intpos+3
end do
! G36b
! G1415
if (logic_g13) then
  intentry = intind_ijcc(ij)
  intpos = intentry
  intspace = intspace_ijcc(ij)
  w0lp = w0g13a*(w0_plp+w1_plp)
  do i=1,intspace
    ivalue = ivalue+1
    ! ArBr -- D^r^r
    value_lpext(ivalue) = w0lp*vint_ci(intpos)
    intpos = intpos+2
  end do
end if
nlp_value = ivalue

end subroutine lp_arbr_ext_svtv_calcuvalue_wyb
