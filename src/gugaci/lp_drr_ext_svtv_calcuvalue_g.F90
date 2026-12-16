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

subroutine lp_drr_ext_svtv_calcuvalue_G(lri,nlp_value)

use gugaci_global, only: ibsm_ext, iesm_ext, index_lpext, index_lpext1, logic_g13, ng_sm, norb_all, norb_inn, norb_number, &
                         value_lpext, w0_plp, w0g13a, w0g36a, w1_plp
use Constants, only: Two, Half
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: lri
integer(kind=iwp), intent(out) :: nlp_value
integer(kind=iwp) :: ibend, ibsta, ira, irb, ivalue, lmb, lra, lrb, nxo
real(kind=wp) :: w0lp

ivalue = 0
! G36a
w0lp = (w0_plp+w1_plp)*w0g36a
do lmb=1,ng_sm
  ibsta = ibsm_ext(lmb)
  ibend = iesm_ext(lmb)
  do irb=ibsta,ibend
    lrb = norb_number(irb)
    do ira=ibsta,irb-1
      lra = norb_number(ira)
      ivalue = ivalue+1
      call TRANS_IJKL_INTPOS(lra,lri,lrb,lri,NXO)
      index_lpext(ivalue) = NXO
      value_lpext(ivalue) = w0lp
      index_lpext1(ivalue) = 0
    end do
  end do
end do

if (logic_g13) then
  !=====================================================================
  ! Drr-DRR
  ! w0lp=Two*w0lp but not One*w0lp is based on that the non-diagonal
  ! just uses the non-triangle <Ci|H|Cj> which designates that I > J.

  w0lp = Half*w0_plp*w0g13a
  w0lp = Two*w0lp
  do LRA=NORB_ALL,NORB_INN+1,-1
    ivalue = ivalue+1
    call TRANS_IJKL_INTPOS(LRA,lri,LRA,lri,NXO)
    index_lpext(ivalue) = NXO
    value_lpext(ivalue) = w0lp
    index_lpext1(ivalue) = 0
  end do
end if
nlp_value = ivalue

end subroutine lp_drr_ext_svtv_calcuvalue_G
