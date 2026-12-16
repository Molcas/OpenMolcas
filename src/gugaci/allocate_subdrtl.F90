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
! Copyright (C) 2007, Bingbing Suo                                     *
!***********************************************************************

subroutine allocate_subdrtl(icase,lent)

use gugaci_global, only: ihyl, iyl, jjl_sub, jphyl, max_node, max_wei
use stdalloc, only: mma_allocate
use Definitions, only: iwp

implicit none
integer(kind=iwp), intent(in) :: icase, lent

call mma_allocate(ihyl,max_wei,label='ihyl')
call mma_allocate(jjl_sub,[1,4],[0,max_node],label='jjl_sub')
call mma_allocate(iyl,[1,4],[0,max_node],label='iyl')
if (icase == 1) then
  call mma_allocate(jphyl,max_node,label='jphyl')
else
  call mma_allocate(jphyl,lent,label='jphyl')
end if

end subroutine allocate_subdrtl
