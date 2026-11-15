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

subroutine memdengrad_alloc()

use Index_Functions, only: nTri_Elem
use gugaci_global, only: denm1, denm2, norb_all
use stdalloc, only: mma_allocate
use Definitions, only: iwp

implicit none
integer(kind=iwp) :: nc, ndim

ndim = nTri_Elem(norb_all)
call mma_allocate(denm1,ndim,label='denm1')
nc = nTri_Elem(ndim)
call mma_allocate(denm2,nc,label='denm2')

end subroutine memdengrad_alloc
