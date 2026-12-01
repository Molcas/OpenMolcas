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

subroutine lp_drl_sum_TT_calcuvalue(lri,lrj,n1415,nlp_value)

use gugaci_global, only: ibsm_ext, iesm_ext, intind_abkk, intspace_abkk, ism_g1415, logic_g1415, ng_sm, norb_dz, norb_number, &
                         value_lpext, vijkk_0sum, vijkk_1sum, vint_ci, voint, w0_plp, w0g14a, w0g15a, w0g36a
use Symmetry_Info, only: Mul
use stdalloc, only: mma_allocate, mma_deallocate
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: lri, lrj
integer(kind=iwp), intent(out) :: n1415, nlp_value
integer(kind=iwp) :: i, ia, iaend, iasta, ib, ibend, ibsta, intpos, intspace, isma, ismb, ivalue, lra, lrb, lrk, lrk0
real(kind=wp) :: w014, w015, w0lp, w14lp, w15lp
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

lrk0 = 1
if (lri == 1) lrk0 = 2
if (lrj == 2) lrk0 = 3
ivalue = 0
! G1415
if (logic_g1415) then

  w014 = w0_plp*w0g14a
  w015 = w0_plp*w0g15a

  w14lp = w014
  w15lp = w015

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
        value_lpext(ivalue) = w15lp*voint(lra,lrk0)+w14lp*voint(lrb,lrk0)
        do lrk=lrk0+1,norb_dz
          if (lrk == lri) cycle
          if (lrk == lrj) cycle
          value_lpext(ivalue) = value_lpext(ivalue)+w15lp*voint(lra,lrk)+w14lp*voint(lrb,lrk)
        end do
      end do
    end do
  end do
end if

n1415 = ivalue
w0lp = w0_plp*w0g36a

do I=1,intspace
  ivalue = ivalue+1
  value_lpext(ivalue) = vint_1(I)*w0lp
end do
nlp_value = ivalue
call mma_deallocate(vint_0)
call mma_deallocate(vint_1)

end subroutine lp_drl_sum_TT_calcuvalue
