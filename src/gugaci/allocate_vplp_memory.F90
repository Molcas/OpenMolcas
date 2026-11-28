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

subroutine allocate_vplp_memory()

use gugaci_global, only: index_lpext, index_lpext1, index_lpext2, logic_br, logic_newbr, lp_coe, lp_head, lp_ltail, lp_lwei, &
                         lp_rtail, lp_rwei, lpnew_coe, lpnew_head, lpnew_ltail, lpnew_lwei, lpnew_rtail, lpnew_rwei, max_tmpvalue, &
                         maxpl, norb_dz, norb_inn, value_lpext, value_lpext1, value_lpext2, vplp_w0, vplp_w1, vplpnew_w0, vplpnew_w1
use stdalloc, only: mma_allocate

implicit none

call mma_allocate(lp_coe,[norb_dz+1,norb_inn+1],[1,maxpl],label='lp_coe')
call mma_allocate(lp_head,maxpl,label='lp_head')
call mma_allocate(lp_ltail,maxpl,label='lp_ltail')
call mma_allocate(lp_rtail,maxpl,label='lp_rtail')
call mma_allocate(lp_lwei,maxpl,label='lp_lwei')
call mma_allocate(lp_rwei,maxpl,label='lp_rwei')
call mma_allocate(vplp_w0,maxpl,label='vplp_w0')
call mma_allocate(vplp_w1,maxpl,label='vplp_w1')
call mma_allocate(logic_br,maxpl,label='logic_br')
call mma_allocate(lpnew_coe,[norb_dz+1,norb_inn+1],[1,maxpl],label='lpnew_coe')
call mma_allocate(lpnew_head,maxpl,label='lpnew_head')
call mma_allocate(lpnew_ltail,maxpl,label='lpnew_ltail')
call mma_allocate(lpnew_rtail,maxpl,label='lpnew_rtail')
call mma_allocate(lpnew_lwei,maxpl,label='lpnew_lwei')
call mma_allocate(lpnew_rwei,maxpl,label='lpnew_rwei')
call mma_allocate(vplpnew_w0,maxpl,label='vplpnew_w0')
call mma_allocate(vplpnew_w1,maxpl,label='vplpnew_w1')
call mma_allocate(logic_newbr,maxpl,label='logic_newbr')

call mma_allocate(value_lpext,max_tmpvalue,label='value_lpext')
call mma_allocate(value_lpext1,max_tmpvalue,label='value_lpext1')
call mma_allocate(value_lpext2,max_tmpvalue,label='value_lpext2')
call mma_allocate(index_lpext,max_tmpvalue,label='index_lpext')
call mma_allocate(index_lpext1,max_tmpvalue,label='index_lpext1')
call mma_allocate(index_lpext2,max_tmpvalue,label='index_lpext2')

end subroutine allocate_vplp_memory
