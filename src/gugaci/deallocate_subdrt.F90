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

subroutine deallocate_subdrt()

use gugaci_global, only: ihy, iy, jj_sub, jphy
use stdalloc, only: mma_deallocate

implicit none

call mma_deallocate(ihy)
call mma_deallocate(jj_sub)
call mma_deallocate(iy)
call mma_deallocate(jphy)

end subroutine deallocate_subdrt
