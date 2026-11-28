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

subroutine change_br_pointer_arrays()

use gugaci_global, only: logic_br, logic_newbr
use Definitions, only: iwp

implicit none
logical(kind=iwp), allocatable :: logic_brtmp(:)

call move_alloc(logic_br,logic_brtmp)
call move_alloc(logic_newbr,logic_br)
call move_alloc(logic_brtmp,logic_newbr)

end subroutine change_br_pointer_arrays
