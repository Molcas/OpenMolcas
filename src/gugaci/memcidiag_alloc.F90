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

subroutine memcidiag_alloc()

use gugaci_global, only: jeh, jph, jwh, maxpl, th, thh
use stdalloc, only: mma_allocate
use Constants, only: Zero

implicit none

call mma_allocate(jph,maxpl,label='jph')
call mma_allocate(jeh,maxpl,label='jeh')
call mma_allocate(jwh,maxpl,label='jwh')
call mma_allocate(th,maxpl,label='th')
call mma_allocate(thh,maxpl,label='thh')
jph(:) = 0
jeh(:) = 0
jwh(:) = 0
th(:) = Zero
thh(:) = Zero

end subroutine memcidiag_alloc
