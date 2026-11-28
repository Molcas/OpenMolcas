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

subroutine g31_diffsym_G(lri,isma,ismb)

use gugaci_global, only: ibsm_ext, icnt_base, iesm_ext, index_lpext, index_lpext1, iwt_orb_ext, m_jd, norb_number, value_lpext, &
                         value_lpext1, w0plp31, w1plp31
use Definitions, only: iwp

implicit none
integer(kind=iwp), intent(in) :: lri, isma, ismb
integer(kind=iwp) :: ia, iaend, iasta, ib, ibend, ibsta, ilwei, lra, lrb, lrc, nxo

LRC = norb_number(m_jd)

ibsta = ibsm_ext(ismb)
ibend = iesm_ext(ismb)
iasta = ibsm_ext(isma)
iaend = iesm_ext(isma)
if (isma == ismb) ibsta = ibsta+1
ilwei = icnt_base+iwt_orb_ext(iasta,ibsta)
do ib=ibsta,ibend
  LRB = norb_number(IB)
  if (isma == ismb) iaend = ib-1
  do ia=iasta,iaend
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

end subroutine g31_diffsym_G
