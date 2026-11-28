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

subroutine gsd_samesym_aaa_G(lri,isma)

use gugaci_global, only: ibsm_ext, icnt_base, iesm_ext, index_lpext, index_lpext1, iwt_orb_ext, m_jd, norb_number, value_lpext, &
                         value_lpext1, w0g28a, w0plp27, w0plp28, w0plp31, w0plp32, w1plp27, w1plp31, w1plp32
use Definitions, only: iwp

implicit none
integer(kind=iwp), intent(in) :: lri, isma
integer(kind=iwp) :: ia, iasta, ib, ibend, ibsta, ic, ilwei, lra, lrb, lrc, nxo

ic = m_jd
lrc = norb_number(ic)

iasta = ibsm_ext(isma)
ibend = iesm_ext(isma)
ibsta = iasta+1

ilwei = icnt_base+iwt_orb_ext(iasta,ibsta)
do ib=ibsta,ic-1
  LRB = norb_number(IB)
  do ia=iasta,ib-1
    LRA = norb_number(IA)
    ! g31   type_12 arbrb^ra^r
    call TRANS_IJKL_INTPOS(LRA,LRC,LRB,LRI,NXO)
    index_lpext(ilwei) = NXO
    value_lpext(ilwei) = w0plp31
    call TRANS_IJKL_INTPOS(LRA,LRI,LRC,LRB,NXO)
    index_lpext1(ilwei) = NXO
    value_lpext1(ilwei) = w1plp31

    ilwei = ilwei+1
  end do
end do

ib = ic
ilwei = icnt_base+iwt_orb_ext(iasta,ib)
do ia=iasta,ib-1
  LRA = norb_number(IA)
  ! g28     Cw-Ar                    330
  call TRANS_IJKL_INTPOS(LRA,LRC,LRI,LRC,NXO)
  index_lpext(ilwei) = NXO
  value_lpext(ilwei) = w0plp28/w0g28a
  call TRANS_IJKL_INTPOS(LRA,LRI,LRC,LRC,NXO)
  index_lpext1(ilwei) = NXO
  value_lpext1(ilwei) = w0plp28

  ilwei = ilwei+1
end do

ia = ic
do ib=ic+1,ibend
  LRB = norb_number(IB)
  ! g25,g27: Bl(20)-Drl(11)         220

  ilwei = icnt_base+iwt_orb_ext(ic,ib)

  call TRANS_IJKL_INTPOS(LRB,LRC,LRI,LRC,NXO)
  index_lpext(ilwei) = NXO
  value_lpext(ilwei) = w0plp27
  call TRANS_IJKL_INTPOS(LRB,LRI,LRC,LRC,NXO)
  index_lpext1(ilwei) = NXO
  value_lpext1(ilwei) = -w1plp27

end do

do ib=ic+1,ibend
  LRB = norb_number(IB)

  ilwei = icnt_base+iwt_orb_ext(iasta,ib)
  do ia=iasta,ic-1
    LRA = norb_number(IA)

    ! g32a   type g12
    call TRANS_IJKL_INTPOS(LRA,LRI,LRB,LRC,NXO)
    index_lpext(ilwei) = NXO
    value_lpext(ilwei) = w0plp32
    call TRANS_IJKL_INTPOS(LRA,LRC,LRB,LRI,NXO)
    index_lpext1(ilwei) = NXO
    value_lpext1(ilwei) = -w1plp32

    ilwei = ilwei+1
  end do
end do

do ib=ic+2,ibend
  LRB = norb_number(IB)

  ilwei = icnt_base+iwt_orb_ext(ic+1,ib)
  do ia=ic+1,ib-1
    LRA = norb_number(IA)

    ! g32b  type 11
    call TRANS_IJKL_INTPOS(LRC,LRB,LRA,LRI,NXO)
    index_lpext(ilwei) = NXO
    value_lpext(ilwei) = w0plp32
    call TRANS_IJKL_INTPOS(LRC,LRA,LRB,LRI,NXO)
    index_lpext1(ilwei) = NXO
    value_lpext1(ilwei) = -w1plp32

    ilwei = ilwei+1
  end do
end do

end subroutine gsd_samesym_aaa_G
