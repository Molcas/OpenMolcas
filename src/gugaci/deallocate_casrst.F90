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

subroutine deallocate_casrst()

use gugaci_global, only: ja, jb, jj, jm, kk
use stdalloc, only: mma_deallocate

implicit none

call mma_deallocate(ja)
call mma_deallocate(jb)
call mma_deallocate(jm)
call mma_deallocate(jj)
call mma_deallocate(kk)

end subroutine deallocate_casrst
