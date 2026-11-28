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

subroutine lp_drl_ext_TT_calcuvalue_G(lri,n1415_value,nlp_value)

use gugaci_global, only: ibsm_ext, iesm_ext, index_lpext, index_lpext1, ism_g1415, logic_g1415, ng_sm, norb_number, value_lpext, &
                         value_lpext1, w0_plp, w0g14a, w0g15a, w0g36a, w1_plp, w1g14a, w1g15a, w1g36a
use Symmetry_Info, only: Mul
use Constants, only: Two
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: lri
integer(kind=iwp), intent(out) :: n1415_value, nlp_value
integer(kind=iwp) :: ia, iaend, iasta, ib, ibend, ibsta, ira, irb, isma, ismb, ivalue, lmb, lra, lrb, nxo
real(kind=wp) :: w014, w015, w0lp, w114, w115, w14lp, w15lp, w1lp

ivalue = 0
! G1415
if (logic_g1415) then

  w014 = w0_plp*w0g14a
  w114 = w1_plp*w1g14a
  w015 = w0_plp*w0g15a
  w115 = w1_plp*w1g15a

  w14lp = w014-w114
  w15lp = w015-w115
  !=========================lyb=========================================
  ! THE W1LP SHOULD BE MULTIPLED BY TWO,BECAUSE WE JUST USE HALF OF THEM
  ! IS H*C CALCULATIONS, ???

  w14lp = w14lp*Two
  w15lp = w15lp*Two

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
        call TRANS_IJKL_INTPOS(lra,LRI,lra,LRI,NXO)
        index_lpext(ivalue) = NXO
        value_lpext(ivalue) = w15lp
        call TRANS_IJKL_INTPOS(lrb,LRI,lrb,LRI,NXO)
        index_lpext1(ivalue) = NXO
        value_lpext1(ivalue) = w14lp
      end do
    end do
  end do
end if

n1415_value = ivalue

w0lp = w0_plp*w0g36a
w1lp = w1_plp*w1g36a

do lmb=1,ng_sm
  ibsta = ibsm_ext(lmb)
  ibend = iesm_ext(lmb)
  do irb=ibsta,ibend
    lrb = norb_number(irb)
    do ira=ibsta,irb-1
      lra = norb_number(ira)
      ivalue = ivalue+1

      call TRANS_IJKL_INTPOS(lra,lrb,lri,lri,NXO)
      index_lpext(ivalue) = NXO
      value_lpext(ivalue) = -Two*w0lp

      call TRANS_IJKL_INTPOS(lra,lri,lrb,lri,NXO)
      index_lpext1(ivalue) = NXO
      value_lpext1(ivalue) = (w0lp-w1lp)

    end do
  end do
end do
nlp_value = ivalue

end subroutine lp_drl_ext_TT_calcuvalue_G
