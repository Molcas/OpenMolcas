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

subroutine lp_drl_ext_SS_calcuvalue(lri,nlp_value)

use gugaci_global, only: intind_abkk, intspace_abkk, logic_g2g4a, value_lpext, vint_ci, w0_plp, w0g2a, w0g36a, w1_plp, w1g2a, w1g36a
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: lri
integer(kind=iwp), intent(out) :: nlp_value
integer(kind=iwp) :: i, intpos, intspace, ivalue
real(kind=wp) :: w0lp, w1lp

intpos = intind_abkk(lri)
intspace = intspace_abkk(lri)
ivalue = 0

! G2G4b
if (logic_g2g4a) then
  w0lp = w0_plp*w0g2a
  w1lp = w1_plp*w1g2a
  !ww0lp = w0_plp*w0g4a
  !ww1lp = w1_plp*w1g4a

  !valuelptmp1 = w0lp
  !w0lp = w0lp-w1lp
  !w1lp = -valuelptmp1*Two
  !valuelptmp1 = ww0lp
  !ww0lp = ww0lp-ww1lp
  !ww1lp = -valuelptmp1*Two

  do i=1,intspace
    ivalue = ivalue+2
    ! Drl -- B^lA^r =4_3
    value_lpext(ivalue) = vint_ci(intpos+1)*w0lp-vint_ci(intpos)*w1lp
    ! Drl -- B^rA^l =4_2
    value_lpext(ivalue-1) = (w0lp-w1lp)*vint_ci(intpos)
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

end subroutine lp_drl_ext_SS_calcuvalue
