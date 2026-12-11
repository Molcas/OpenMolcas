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

subroutine g_dd_ext_sequence_G(ism)

use gugaci_global, only: ibsm_ext, ican_a, icano_nnend, icano_nnsta, icnt_base, iesm_ext, index_lpext, index_lpext1, index_lpext2, &
                         norb_number, value_lpext2
use Constants, only: One
use Definitions, only: iwp

implicit none
integer(kind=iwp), intent(in) :: ism
integer(kind=iwp) :: ia, iasta, ib, ibend, ibsta, ilwei, lra, lrb, nac

icano_nnsta = 2
icnt_base = 0
iasta = ibsm_ext(ism)
ibsta = iasta+1
ibend = iesm_ext(ism)
ilwei = 0
do ib=ibsta,ibend
  lrb = norb_number(ib)
  do ia=iasta,ib-1
    lra = norb_number(ia)
    ilwei = ilwei+1
    index_lpext(ilwei) = 0
    index_lpext1(ilwei) = 0

    NAC = ICAN_A(LRA)+LRB
    index_lpext2(ilwei) = NAC
    value_lpext2(ilwei) = One
  end do
end do
icano_nnend = ibend-iasta+1
call complete_ext_loop_G()

end subroutine g_dd_ext_sequence_G
