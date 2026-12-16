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

subroutine lp_drl_sum_SS_calcuvalue(lri,lrj,nlp_value)

use gugaci_global, only: intind_abkk, intspace_abkk, logic_g2g4a, value_lpext, vijkk_0sum, vijkk_1sum, vint_ci, w0_plp, w0g2a, &
                         w0g36a, w1_plp, w1g2a, w1g36a
use stdalloc, only: mma_allocate, mma_deallocate
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: lri, lrj
integer(kind=iwp), intent(out) :: nlp_value
integer(kind=iwp) :: i, intpos, intspace, ivalue
real(kind=wp) :: w0lp, w1lp
real(kind=wp), allocatable :: vint_0(:), vint_1(:)

intspace = intspace_abkk(1)
call mma_allocate(vint_0,intspace,label='vint_0')
call mma_allocate(vint_1,intspace,label='vint_1')
vint_0(1:intspace) = vijkk_0sum(1:intspace)
vint_1(1:intspace) = vijkk_1sum(1:intspace)

if (lri /= 0) then
  intpos = intind_abkk(lri)
  do I=1,intspace
    vint_0(I) = vint_0(I)-vint_ci(intpos)
    vint_1(I) = vint_1(I)-vint_ci(intpos+1)
    intpos = intpos+2
  end do
end if
if (lrj /= 0) then
  intpos = intind_abkk(lrj)
  do I=1,intspace
    vint_0(I) = vint_0(I)-vint_ci(intpos)
    vint_1(I) = vint_1(I)-vint_ci(intpos+1)
    intpos = intpos+2
  end do
end if

ivalue = 0
! G2G4b
if (logic_g2g4a) then
  w0lp = w0_plp*w0g2a
  w1lp = w1_plp*w1g2a
  do i=1,intspace
    ivalue = ivalue+2
    ! Drl -- B^lA^r =4_3
    value_lpext(ivalue) = vint_1(i)*w0lp-vint_0(i)*w1lp
    ! Drl -- B^rA^l =4_2
    value_lpext(ivalue-1) = (w0lp-w1lp)*vint_0(i)
  end do
end if

w0lp = w0_plp*w0g36a
w1lp = w1_plp*w1g36a

do I=1,intspace
  ivalue = ivalue+1
  value_lpext(ivalue) = vint_1(i)*w0lp-vint_0(i)*w1lp
end do

w0lp = w0_plp*w0g36a
w1lp = w1_plp*w1g36a

do I=1,intspace
  ivalue = ivalue+1
  value_lpext(ivalue) = vint_1(i)*w0lp-vint_0(i)*w1lp
end do
nlp_value = ivalue
call mma_deallocate(vint_0)
call mma_deallocate(vint_1)

end subroutine lp_drl_sum_SS_calcuvalue
