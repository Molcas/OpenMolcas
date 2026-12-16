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

subroutine lp_drr_ext_svtv_calcuvalue_wyb(lri,nlp_value)

use gugaci_global, only: intind_abkk, intspace_abkk, logic_g13, norb_all, norb_inn, value_lpext, vint_ci, voint, w0_plp, w0g13a, &
                         w0g36a, w1_plp
use Constants, only: Half
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: lri
integer(kind=iwp), intent(out) :: nlp_value
integer(kind=iwp) :: i, intpos, intspace, ivalue, lra
real(kind=wp) :: w0lp

intpos = intind_abkk(lri)
intspace = intspace_abkk(lri)
ivalue = 0
! G36a
w0lp = (w0_plp+w1_plp)*w0g36a
do I=1,intspace
  ivalue = ivalue+1
  value_lpext(ivalue) = vint_ci(intpos)*w0lp
  intpos = intpos+2
end do

if (logic_g13) then
  w0lp = Half*w0_plp*w0g13a
  do lra=norb_all,norb_inn+1,-1
    ivalue = ivalue+1
    value_lpext(ivalue) = voint(lra,lri)*w0lp
  end do
end if
nlp_value = ivalue

end subroutine lp_drr_ext_svtv_calcuvalue_wyb
