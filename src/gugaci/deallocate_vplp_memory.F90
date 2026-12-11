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

subroutine deallocate_vplp_memory()

use gugaci_global, only: index_lpext, index_lpext1, index_lpext2, logic_br, logic_newbr, lp_coe, lp_head, lp_ltail, lp_lwei, &
                         lp_rtail, lp_rwei, lpnew_coe, lpnew_head, lpnew_ltail, lpnew_lwei, lpnew_rtail, lpnew_rwei, value_lpext, &
                         value_lpext1, value_lpext2, vplp_w0, vplp_w1, vplpnew_w0, vplpnew_w1
use stdalloc, only: mma_deallocate

implicit none

call mma_deallocate(lp_coe)
call mma_deallocate(lp_head)
call mma_deallocate(lp_ltail)
call mma_deallocate(lp_rtail)
call mma_deallocate(lp_lwei)
call mma_deallocate(lp_rwei)
call mma_deallocate(vplp_w0)
call mma_deallocate(vplp_w1)
call mma_deallocate(logic_br)
call mma_deallocate(lpnew_coe)
call mma_deallocate(lpnew_head)
call mma_deallocate(lpnew_ltail)
call mma_deallocate(lpnew_rtail)
call mma_deallocate(lpnew_lwei)
call mma_deallocate(lpnew_rwei)
call mma_deallocate(vplpnew_w0)
call mma_deallocate(vplpnew_w1)
call mma_deallocate(logic_newbr)

call mma_deallocate(value_lpext)
call mma_deallocate(value_lpext1)
call mma_deallocate(value_lpext2)
call mma_deallocate(index_lpext)
call mma_deallocate(index_lpext1)
call mma_deallocate(index_lpext2)

end subroutine deallocate_vplp_memory
