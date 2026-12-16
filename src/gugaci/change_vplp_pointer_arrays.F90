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

subroutine change_vplp_pointer_arrays()

use gugaci_global, only: lp_head, lp_ltail, lp_lwei, lp_rtail, lp_rwei, lpnew_head, lpnew_ltail, lpnew_lwei, lpnew_rtail, &
                         lpnew_rwei, vplp_w0, vplp_w1, vplpnew_w0, vplpnew_w1
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), allocatable :: iplptmp(:)
real(kind=wp), allocatable :: plptmp(:)

call move_alloc(vplp_w0,plptmp)
call move_alloc(vplpnew_w0,vplp_w0)
call move_alloc(plptmp,vplpnew_w0)

call move_alloc(vplp_w1,plptmp)
call move_alloc(vplpnew_w1,vplp_w1)
call move_alloc(plptmp,vplpnew_w1)

call move_alloc(lp_head,iplptmp)
call move_alloc(lpnew_head,lp_head)
call move_alloc(iplptmp,lpnew_head)

call move_alloc(lp_lwei,iplptmp)
call move_alloc(lpnew_lwei,lp_lwei)
call move_alloc(iplptmp,lpnew_lwei)

call move_alloc(lp_rwei,iplptmp)
call move_alloc(lpnew_rwei,lp_rwei)
call move_alloc(iplptmp,lpnew_rwei)

call move_alloc(lp_ltail,iplptmp)
call move_alloc(lpnew_ltail,lp_ltail)
call move_alloc(iplptmp,lpnew_ltail)

call move_alloc(lp_rtail,iplptmp)
call move_alloc(lpnew_rtail,lp_rtail)
call move_alloc(iplptmp,lpnew_rtail)

end subroutine change_vplp_pointer_arrays
