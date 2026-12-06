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

subroutine change_coe_pointer_arrays()

use gugaci_global, only: lp_coe, lpnew_coe
use Definitions, only: iwp

implicit none
integer(kind=iwp), allocatable :: icoetmp(:,:)

call move_alloc(lp_coe,icoetmp)
call move_alloc(lpnew_coe,lp_coe)
call move_alloc(icoetmp,lpnew_coe)

end subroutine change_coe_pointer_arrays
