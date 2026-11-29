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

subroutine g32b_diffsym_G(lri,isma,ismb)

use gugaci_global, only: ibsm_ext, icnt_base, iesm_ext, index_lpext, index_lpext1, iwt_orb_ext, m_jd, norb_number, value_lpext, &
                         value_lpext1, w0plp32, w1plp32
use Definitions, only: iwp

implicit none
integer(kind=iwp), intent(in) :: lri, isma, ismb
integer(kind=iwp) :: ia, iaend, iasta, ib, ibend, ibsta, ilwei, lra, lrb, lrc, nxo

LRC = norb_number(m_jd)
ibsta = ibsm_ext(ismb)
ibend = iesm_ext(ismb)
iasta = ibsm_ext(isma)
iaend = iesm_ext(isma)
if (ismb == isma) ibsta = ibsta+1
ilwei = icnt_base+iwt_orb_ext(iasta,ibsta)
do ib=ibsta,ibend
  LRB = norb_number(IB)
  do ia=iasta,min(iaend,ib-1)
    LRA = norb_number(IA)
    ! g32b
    call TRANS_IJKL_INTPOS(LRC,LRB,LRA,LRI,NXO)
    index_lpext(ilwei) = NXO
    value_lpext(ilwei) = w0plp32
    call TRANS_IJKL_INTPOS(LRC,LRA,LRB,LRI,NXO)
    index_lpext1(ilwei) = NXO
    value_lpext1(ilwei) = -w1plp32

    ilwei = ilwei+1
  end do
end do

end subroutine g32b_diffsym_G
