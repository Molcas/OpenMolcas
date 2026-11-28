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

subroutine lp_arbl_ext_dd_calcuvalue_G(lri,lrj,iml,imr,nlp_value)

use gugaci_global, only: ibsm_ext, iesm_ext, index_lpext, index_lpext1, int_dd_drl, logic_g49a, logic_g49b, logic_g50, &
                         norb_number, value_lpext, value_lpext1, w0_plp, w0gdd, w1_plp, w1gdd
use Constants, only: Two
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: lri, lrj, iml, imr
integer(kind=iwp), intent(out) :: nlp_value
integer(kind=iwp) :: ira, irb, ivalue, lra, lrb, nlbf, nlef, nrbf, nref, nxo
real(kind=wp) :: valuetmp1, w0lp, w1lp

nlbf = ibsm_ext(iml)
nlef = iesm_ext(iml)
nrbf = ibsm_ext(imr)
nref = iesm_ext(imr)

w0lp = w0_plp*w0gdd
w1lp = w1_plp*w1gdd
valuetmp1 = w0lp
w0lp = w0lp-w1lp
w1lp = -valuetmp1*Two
ivalue = 0
! G50
if (logic_g50) then
  if (logic_g49b) then

    do ira=nlbf,nlef
      lra = norb_number(ira)
      ivalue = ivalue+1
      call TRANS_IJKL_INTPOS(lrj,lra,lri,lra,NXO)
      index_lpext(ivalue) = NXO
      value_lpext(ivalue) = w0lp
      call TRANS_IJKL_INTPOS(lrj,lri,lra,lra,NXO)
      index_lpext1(ivalue) = NXO
      value_lpext1(ivalue) = w1lp
    end do
  end if

  ivalue = ivalue+int_dd_drl

  do irb=nlbf,nlef
    lrb = norb_number(irb)
    !lsmb = lsm(irb)
    do ira=nlbf,irb-1
      lra = norb_number(ira)
      !lsma = lsm(ira)
      !lsmba = Mul(lsmb,lsma)
      ivalue = ivalue+1
      call TRANS_IJKL_INTPOS(lra,lri,lrj,lrb,NXO)
      index_lpext(ivalue) = NXO
      value_lpext(ivalue) = w0lp
      call TRANS_IJKL_INTPOS(lra,lrb,lrj,lri,NXO)
      index_lpext1(ivalue) = NXO
      value_lpext1(ivalue) = w1lp
    end do
  end do
  do irb=nlbf,nlef
    lrb = norb_number(irb)
    !lsmb = lsm(irb)
    do ira=nlbf,irb-1
      lra = norb_number(ira)
      !lsma = lsm(ira)
      !lsmba = Mul(lsmb,lsma)
      ivalue = ivalue+1
      call TRANS_IJKL_INTPOS(lra,lrj,lrb,lri,NXO)
      index_lpext(ivalue) = NXO
      value_lpext(ivalue) = w0lp
      call TRANS_IJKL_INTPOS(lra,lrb,lrj,lri,NXO)
      index_lpext1(ivalue) = NXO
      value_lpext1(ivalue) = w1lp
    end do
  end do

else
  ivalue = ivalue+int_dd_drl
  if (logic_g49a) then
    ! G49a:Bl_Ar  line=12
    do irb=nrbf,nref
      lrb = norb_number(irb)
      do ira=nlbf,nlef
        lra = norb_number(ira)

        ivalue = ivalue+1
        call TRANS_IJKL_INTPOS(lra,lri,lrj,lrb,NXO)
        index_lpext(ivalue) = NXO
        value_lpext(ivalue) = w0lp
        call TRANS_IJKL_INTPOS(lra,lrb,lrj,lri,NXO)
        index_lpext1(ivalue) = NXO
        value_lpext1(ivalue) = w1lp
      end do
    end do
  else
    ! G49b:Br_Al  line=11
    do irb=nlbf,nlef
      lrb = norb_number(irb)
      do ira=nrbf,nref
        lra = norb_number(ira)

        ivalue = ivalue+1
        call TRANS_IJKL_INTPOS(lra,lrj,lrb,lri,NXO)
        index_lpext(ivalue) = NXO
        value_lpext(ivalue) = w0lp
        call TRANS_IJKL_INTPOS(lra,lrb,lrj,lri,NXO)
        index_lpext1(ivalue) = NXO
        value_lpext1(ivalue) = w1lp
      end do
    end do
  end if
end if
nlp_value = ivalue

end subroutine lp_arbl_ext_dd_calcuvalue_G
