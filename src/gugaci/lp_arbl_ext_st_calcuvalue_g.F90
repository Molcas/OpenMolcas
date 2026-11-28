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

subroutine lp_arbl_ext_st_calcuvalue_G(lri,lrj,nlp_value)

use gugaci_global, only: ibsm_ext, iesm_ext, index_lpext, index_lpext1, ism_g1415, logic_g13, logic_g1415, logic_g2g4a, &
                         logic_g2g4b, lsm_inn, ng_sm, norb_ext, norb_number, value_lpext, value_lpext1, w0_plp, w0g13a, w0g14a, &
                         w0g15a, w0g2a, w0g2b, w0g36a, w0g36b, w0g4a, w0g4b, w1_plp, w1g14a, w1g15a, w1g2a, w1g2b, w1g36a, w1g36b, &
                         w1g4a, w1g4b
use Symmetry_Info, only: Mul
use Constants, only: Two
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: lri, lrj
integer(kind=iwp), intent(out) :: nlp_value
integer(kind=iwp) :: ia, iaend, iasta, ib, ibend, ibsta, isma, ismb, ivalue, lra, lrb, lsma, lsmb, lsmi, lsmij, lsmj, nxo
real(kind=wp) :: valuelptmp1, w0lp, w1lp, ww0lp, ww1lp

ivalue = 0
! G1415
if (logic_g1415) then

  w0lp = w0_plp*w0g14a
  w1lp = w1_plp*w1g14a
  ww0lp = w0_plp*w0g15a
  ww1lp = w1_plp*w1g15a

  valuelptmp1 = w0lp
  w0lp = w0lp-w1lp
  w1lp = -valuelptmp1*Two
  valuelptmp1 = ww0lp
  ww0lp = ww0lp-ww1lp
  ww1lp = -valuelptmp1*Two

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
        call TRANS_IJKL_INTPOS(LRJ,lrb,LRI,lrb,NXO)
        index_lpext(ivalue) = NXO
        value_lpext(ivalue) = w0lp
        call TRANS_IJKL_INTPOS(LRJ,LRI,lrb,lrb,NXO)
        index_lpext1(ivalue) = NXO
        value_lpext1(ivalue) = w1lp

        ivalue = ivalue+1
        call TRANS_IJKL_INTPOS(LRJ,lra,LRI,lra,NXO)
        index_lpext(ivalue) = NXO
        value_lpext(ivalue) = ww0lp
        call TRANS_IJKL_INTPOS(LRJ,LRI,lra,lra,NXO)
        index_lpext1(ivalue) = NXO
        value_lpext1(ivalue) = ww1lp
      end do
    end do
  end do
end if
! G13
if (logic_g13) then
  w0lp = w0g13a*w0_plp
  do ia=1,norb_ext
    lra = norb_number(ia)

    ivalue = ivalue+1
    call TRANS_IJKL_INTPOS(LRJ,lra,LRI,lra,NXO)
    index_lpext(ivalue) = NXO
    value_lpext(ivalue) = w0lp
    call TRANS_IJKL_INTPOS(LRJ,LRI,lra,lra,NXO)
    index_lpext1(ivalue) = NXO
    value_lpext1(ivalue) = -w0lp*Two

    ivalue = ivalue+1
    index_lpext(ivalue) = 0
    index_lpext1(ivalue) = 0

  end do
end if

lsmi = lsm_inn(lri)
lsmj = lsm_inn(lrj)
lsmij = Mul(lsmi,lsmj)

! G2G4a
if (logic_g2g4a) then

  w0lp = w0_plp*w0g2a
  w1lp = w1_plp*w1g2a
  ww0lp = w0_plp*w0g4a
  ww1lp = w1_plp*w1g4a

  valuelptmp1 = w0lp
  w0lp = w0lp-w1lp
  w1lp = -valuelptmp1*Two
  valuelptmp1 = ww0lp
  ww0lp = ww0lp-ww1lp
  ww1lp = -valuelptmp1*Two

  do lsmb=1,ng_sm
    lsma = Mul(lsmij,lsmb)
    if (lsma > lsmb) cycle
    ibsta = ibsm_ext(lsmb)
    ibend = iesm_ext(lsmb)
    iasta = ibsm_ext(lsma)
    iaend = iesm_ext(lsma)
    if (lsmb == lsma) ibsta = ibsta+1
    do ib=ibsta,ibend
      LRB = norb_number(ib)
      do ia=iasta,min(iaend,ib-1)
        LRA = norb_number(ia)
        ! ArBl -- B^lA^r =12
        ivalue = ivalue+1
        call TRANS_IJKL_INTPOS(lra,lri,lrj,lrb,NXO)
        index_lpext(ivalue) = NXO
        value_lpext(ivalue) = w0lp
        call TRANS_IJKL_INTPOS(lra,lrb,lrj,lri,NXO)
        index_lpext1(ivalue) = NXO
        value_lpext1(ivalue) = w1lp
        ! ArBl -- B^rA^l =11
        ivalue = ivalue+1
        call TRANS_IJKL_INTPOS(lra,lrj,lrb,lri,NXO)
        index_lpext(ivalue) = NXO
        value_lpext(ivalue) = ww0lp
        call TRANS_IJKL_INTPOS(lra,lrb,lrj,lri,NXO)
        index_lpext1(ivalue) = NXO
        value_lpext1(ivalue) = ww1lp
      end do
    end do
  end do
else

  ! G2G4b
  if (logic_g2g4b) then

    w0lp = w0_plp*w0g2b
    w1lp = w1_plp*w1g2b
    ww0lp = w0_plp*w0g4b
    ww1lp = w1_plp*w1g4b

    valuelptmp1 = w0lp
    w0lp = w0lp-w1lp
    w1lp = -valuelptmp1*Two
    valuelptmp1 = ww0lp
    ww0lp = ww0lp-ww1lp
    ww1lp = -valuelptmp1*Two

    do lsmb=1,ng_sm
      lsma = Mul(lsmij,lsmb)
      if (lsma > lsmb) cycle
      ibsta = ibsm_ext(lsmb)
      ibend = iesm_ext(lsmb)
      iasta = ibsm_ext(lsma)
      iaend = iesm_ext(lsma)
      if (lsmb == lsma) ibsta = ibsta+1
      do ib=ibsta,ibend
        LRB = norb_number(ib)
        do ia=iasta,min(iaend,ib-1)
          LRA = norb_number(ia)
          ! ArBl -- B^lA^r =12
          ivalue = ivalue+1
          call TRANS_IJKL_INTPOS(lra,lri,lrj,lrb,NXO)
          index_lpext(ivalue) = NXO
          value_lpext(ivalue) = ww0lp
          call TRANS_IJKL_INTPOS(lra,lrb,lrj,lri,NXO)
          index_lpext1(ivalue) = NXO
          value_lpext1(ivalue) = ww1lp
          ! ArBl -- B^rA^l =11
          ivalue = ivalue+1
          call TRANS_IJKL_INTPOS(lra,lrj,lrb,lri,NXO)
          index_lpext(ivalue) = NXO
          value_lpext(ivalue) = w0lp
          call TRANS_IJKL_INTPOS(lra,lrb,lrj,lri,NXO)
          index_lpext1(ivalue) = NXO
          value_lpext1(ivalue) = w1lp
        end do
      end do
    end do

  end if

end if
! G36a

w0lp = w0_plp*w0g36a
w1lp = w1_plp*w1g36a
valuelptmp1 = w0lp
w0lp = w0lp-w1lp
w1lp = -valuelptmp1*Two
do lsmb=1,ng_sm
  lsma = Mul(lsmij,lsmb)
  if (lsma > lsmb) cycle
  ibsta = ibsm_ext(lsmb)
  ibend = iesm_ext(lsmb)
  iasta = ibsm_ext(lsma)
  iaend = iesm_ext(lsma)
  if (lsmb == lsma) ibsta = ibsta+1
  do ib=ibsta,ibend
    LRB = norb_number(ib)
    do ia=iasta,min(iaend,ib-1)
      LRA = norb_number(ia)
      ! ArBl -- B^lA^r =12
      ivalue = ivalue+1
      call TRANS_IJKL_INTPOS(lra,lri,lrj,lrb,NXO)
      index_lpext(ivalue) = NXO
      value_lpext(ivalue) = w0lp
      call TRANS_IJKL_INTPOS(lra,lrb,lrj,lri,NXO)
      index_lpext1(ivalue) = NXO
      value_lpext1(ivalue) = w1lp
    end do
  end do
end do
! G36b

w0lp = w0_plp*w0g36b
w1lp = w1_plp*w1g36b
valuelptmp1 = w0lp
w0lp = w0lp-w1lp
w1lp = -valuelptmp1*Two
do lsmb=1,ng_sm
  lsma = Mul(lsmij,lsmb)
  if (lsma > lsmb) cycle
  ibsta = ibsm_ext(lsmb)
  ibend = iesm_ext(lsmb)
  iasta = ibsm_ext(lsma)
  iaend = iesm_ext(lsma)
  if (lsmb == lsma) ibsta = ibsta+1
  do ib=ibsta,ibend
    LRB = norb_number(ib)
    do ia=iasta,min(iaend,ib-1)
      LRA = norb_number(ia)
      ivalue = ivalue+1
      ! ArBl -- B^rA^l =11
      call TRANS_IJKL_INTPOS(lra,lrj,lrb,lri,NXO)
      index_lpext(ivalue) = NXO
      value_lpext(ivalue) = w0lp
      call TRANS_IJKL_INTPOS(lra,lrb,lrj,lri,NXO)
      index_lpext1(ivalue) = NXO
      value_lpext1(ivalue) = w1lp
    end do
  end do
end do
nlp_value = ivalue

end subroutine lp_arbl_ext_st_calcuvalue_G
