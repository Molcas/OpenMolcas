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

subroutine mem_intinnindex_alloc()

use gugaci_global, only: intind_abkk, intind_iabc, intind_iaqq, intind_ijab, intind_ijcc, intind_ijka, intspace_abkk, &
                         intspace_ijab, intspace_ijcc, loij, loij_all, loijk, loijk_all, nabc, ngw2, ngw3, norb_all, norb_inn, &
                         vdint, voint
use stdalloc, only: mma_allocate
use Constants, only: Zero
use Definitions, only: iwp

implicit none
integer(kind=iwp) :: lent

call mma_allocate(loij,50000,label='loij')
call mma_allocate(loijk,1384150,label='loijk')
call mma_allocate(loij_all,50000,label='loij_all')
call mma_allocate(loijk_all,1384150,label='loijk_all')
loij(1:50000) = 0
loijk(1:1384150) = 0
loijk_all(1:50000) = 0
loijk_all(1:1384150) = 0

call mma_allocate(intind_iaqq,50000,label='intind_iaqq')
call mma_allocate(intind_abkk,50000,label='intind_abkk')
lent = norb_inn*nabc+norb_all+ngw2(norb_all)+ngw3(norb_all) !2*norb_ext*norb_ext*norb_ext
call mma_allocate(intind_iabc,lent,label='intind_iabc')
call mma_allocate(intind_ijka,50000,label='intind_ijka')
call mma_allocate(intind_ijcc,50000,label='intind_ijcc')
call mma_allocate(intind_ijab,50000,label='intind_ijab')
intind_iaqq(1:50000) = 0
intind_abkk(1:50000) = 0
intind_iabc(1:lent) = 0
intind_ijka(1:50000) = 0
intind_ijcc(1:50000) = 0
intind_ijab(1:50000) = 0

call mma_allocate(intspace_abkk,50000,label='inspace_abkk')
call mma_allocate(intspace_ijcc,50000,label='inspace_ijcc')
call mma_allocate(intspace_ijab,50000,label='inspace_ijab')
intspace_abkk(1:50000) = 0
intspace_ijcc(1:50000) = 0
intspace_ijab(1:50000) = 0

voint(:,:) = Zero
vdint(:,:) = Zero

end subroutine mem_intinnindex_alloc
