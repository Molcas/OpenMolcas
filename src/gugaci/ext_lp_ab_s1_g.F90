!***********************************************************************
! This file is part of OpenMolcas.                                     *
!                                                                      *
! OpenMolcas is free software; you can redistribute it and/or modify   *
! it under the terms of the GNU Lesser General Public License, v. 2.1. *
! OpenMolcas is distributed in the hope that it will be useful, but it *
! is provided "as is" and without any express or implied warranties.   *
! For more details see the full text of the license in the file        *
! LICENSE or in <http://www.gnu.org/licenses/>.                        *
!                                                                      *
! Copyright (C) 2009, Bingbing Suo                                     *
!***********************************************************************

subroutine ext_lp_ab_s1_G(id)

use gugaci_global, only: ibsm_ext, ican_a, icnt_base, iesm_ext, index_lpext, index_lpext1, index_lpext2, ng_sm, norb_number, &
                         v_sqtwo, value_lpext, value_lpext2
use Constants, only: Two
use Definitions, only: iwp

implicit none
integer(kind=iwp), intent(in) :: id
integer(kind=iwp) :: ia, iasta, ib, ibend, ibsta, ic, ilwei, ismb, lra, lrb, lrc, lrd, nac, nxo

!write(nf2,*) 'ext_lp_ab_s1'
lrd = norb_number(id)
ilwei = icnt_base

do ismb=1,ng_sm
  iasta = ibsm_ext(ismb)
  ibend = iesm_ext(ismb)
  ibsta = iasta+1
  do ib=ibsta,ibend
    lrb = norb_number(ib)
    do ia=iasta,ib-1
      lra = norb_number(ia)
      if ((ib == id) .or. (ia == id)) then
        ! g2   arar+ar(head)ar
        ilwei = ilwei+1
        call TRANS_IJKL_INTPOS(lra,lrd,lrb,lrd,NXO)
        index_lpext(ilwei) = NXO
        value_lpext(ilwei) = v_sqtwo
        index_lpext1(ilwei) = 0
        NAC = ICAN_A(LRA)+LRB
        index_lpext2(ilwei) = NAC
        value_lpext2(ilwei) = v_sqtwo
      else
        ! g6g7g8
        ilwei = ilwei+1
        call TRANS_IJKL_INTPOS(lra,lrd,lrb,lrd,NXO)
        index_lpext(ilwei) = NXO
        value_lpext(ilwei) = v_sqtwo
        index_lpext1(ilwei) = 0
        index_lpext2(ilwei) = 0
      end if
    end do
  end do
end do
! g1
!=======================================================================
! Drr-DRR
! WL=Two but not One is based on that the non-diagonal just uses th
! non-triangle <Ci|H|Cj> which designates that I > J.

do ic=1,id-1
  lrc = norb_number(ic)
  ilwei = ilwei+1
  call TRANS_IJKL_INTPOS(lrc,lrd,lrc,lrd,NXO)
  index_lpext(ilwei) = NXO
  value_lpext(ilwei) = Two
  index_lpext1(ilwei) = 0
  index_lpext2(ilwei) = 0
end do

end subroutine ext_lp_ab_s1_G
