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

subroutine mem_intinnindex_dealloc()

use gugaci_global, only: intind_abkk, intind_iabc, intind_iaqq, intind_ijab, intind_ijcc, intind_ijka, intspace_abkk, &
                         intspace_ijab, intspace_ijcc, loij, loij_all, loijk, loijk_all
use stdalloc, only: mma_deallocate

implicit none

call mma_deallocate(loij)
call mma_deallocate(loijk)
call mma_deallocate(loij_all)
call mma_deallocate(loijk_all)

call mma_deallocate(intind_iaqq)
call mma_deallocate(intind_abkk)
call mma_deallocate(intind_iabc)
call mma_deallocate(intind_ijka)
call mma_deallocate(intind_ijcc)
call mma_deallocate(intind_ijab)

call mma_deallocate(intspace_abkk)
call mma_deallocate(intspace_ijcc)
call mma_deallocate(intspace_ijab)

end subroutine mem_intinnindex_dealloc
