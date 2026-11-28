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

subroutine gsd_arlp_s1_G(lri)

use gugaci_global, only: icnt_base, index_lpext, index_lpext1, isegdownwei, m_jd, norb_ext, norb_number, value_lpext, w0plp26, &
                         w0plp29, w0plp30
use Definitions, only: iwp

implicit none
integer(kind=iwp), intent(in) :: lri
integer(kind=iwp) :: ic, ilwei, is1orb, lrc, lrk, nxo

ic = m_jd
lrc = norb_number(ic)

ilwei = icnt_base+isegdownwei-norb_ext+1
do is1orb=1,ic-1
  ! g30 -B^rD^rr
  lrk = norb_number(is1orb)
  call TRANS_IJKL_INTPOS(LRC,LRK,LRI,LRK,NXO)
  index_lpext(ilwei) = NXO
  value_lpext(ilwei) = w0plp30
  index_lpext1(ilwei) = 0

  ilwei = ilwei+1
end do

! g26 -A^r     610
lrk = norb_number(ic)
call TRANS_IJKL_INTPOS(LRC,LRK,LRI,LRK,NXO)
index_lpext(ilwei) = NXO
value_lpext(ilwei) = w0plp26
index_lpext1(ilwei) = 0

ilwei = ilwei+1

! g29 -Dl^rA^l
do is1orb=ic+1,norb_ext
  lrk = norb_number(is1orb)
  call TRANS_IJKL_INTPOS(LRC,LRK,LRI,LRK,NXO)
  index_lpext(ilwei) = NXO
  value_lpext(ilwei) = w0plp29
  index_lpext1(ilwei) = 0

  ilwei = ilwei+1
end do

end subroutine gsd_arlp_s1_G
