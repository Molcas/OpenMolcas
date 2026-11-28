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

subroutine lp9_drlbl_sum_calcuvalue_G(lri,lrk,isma,nv)

use gugaci_global, only: ibsm_ext, index_lpext, index_lpext1, nlsm_ext, norb_number, value_lpext, value_lpext1, w0_sdplp, &
                         w0_sdplp25, w0g25, w1_sdplp25
use Constants, only: Two
use Definitions, only: iwp

implicit none
integer(kind=iwp), intent(in) :: lri, lrk, isma
integer(kind=iwp), intent(out) :: nv
integer(kind=iwp) :: ira, ivalue, lra, m_ia, next_sta, nxo

next_sta = ibsm_ext(isma)-1
w0_sdplp25 = w0_sdplp*w0g25
w1_sdplp25 = -Two*w0_sdplp*w0g25

ivalue = 0
do m_ia=1,nlsm_ext(isma)
  ira = m_ia+next_sta
  LRA = norb_number(ira)
  ivalue = ivalue+1
  call TRANS_IJKL_INTPOS(LRA,LRK,LRI,LRK,NXO)
  index_lpext(ivalue) = NXO
  value_lpext(ivalue) = w0_sdplp25
  call TRANS_IJKL_INTPOS(LRA,LRI,LRK,LRK,NXO)
  index_lpext1(ivalue) = NXO
  value_lpext1(ivalue) = w1_sdplp25
end do
nv = ivalue

end subroutine lp9_drlbl_sum_calcuvalue_G
