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

subroutine lp_drl_ext_SS_calcuvalue_G(lri,nlp_value)

use gugaci_global, only: ibsm_ext, iesm_ext, index_lpext, index_lpext1, logic_g2g4a, ng_sm, norb_number, value_lpext, &
                         value_lpext1, w0_plp, w0g2a, w0g36a, w1_plp, w1g2a, w1g36a
use Constants, only: Two
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: lri
integer(kind=iwp), intent(out) :: nlp_value
integer(kind=iwp) :: ibend, ibsta, ira, irb, ivalue, lmb, lra, lrb, nxo
real(kind=wp) :: w0lp, w1lp

ivalue = 0

! G2G4b
if (logic_g2g4a) then
  w0lp = w0_plp*w0g2a
  w1lp = w1_plp*w1g2a

  do lmb=1,ng_sm
    ibsta = ibsm_ext(lmb)
    ibend = iesm_ext(lmb)
    do irb=ibsta,ibend
      lrb = norb_number(irb)
      do ira=ibsta,irb-1
        lra = norb_number(ira)

        ivalue = ivalue+2
        ! Drl -- B^lA^r =4_3
        call TRANS_IJKL_INTPOS(lra,lrb,lri,lri,NXO)
        index_lpext(ivalue) = NXO
        value_lpext(ivalue) = -Two*w0lp

        call TRANS_IJKL_INTPOS(lra,lri,lrb,lri,NXO)
        index_lpext1(ivalue) = NXO
        value_lpext1(ivalue) = (w0lp-w1lp)

      end do
    end do
  end do
end if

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

end subroutine lp_drl_ext_SS_calcuvalue_G
