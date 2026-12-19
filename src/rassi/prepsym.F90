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
! Copyright (C) 2023-2026, Andy Kaiser                                 *
!***********************************************************************

subroutine prepsym(nsym)
! Monomer calculated with symmetry: sets the number of basis functions of
! both monomers (the dimer runfile AUXRFIL1 is without symmetry) and stores
! nsym, NBASF, NISH and NASH per irrep (item ExcSymm of the monomer file)
! for calc_sapt_symm.

use Basis_Info, only: nBas
use Exc_IO, only: Exc_PutI, ExcSymm
use frenkel_global_vars, only: labb, nbas_A, nbas_B, nbas_totA, nbas_totAB, nbas_totB, nsymA, nsymB
use rassi_data, only: NASH, NBASF, NISH
use RASSI_aux, only: IPGLOB
use stdalloc, only: mma_allocate, mma_deallocate
use Definitions, only: iwp, u6

implicit none
integer(kind=iwp), intent(in) :: nsym
integer(kind=iwp) :: i
integer(kind=iwp), allocatable :: SymInfo(:)

! get number of basis functions for the different monomers
! (nbas_A and nbas_B are deallocated at the end of rassi)
if (IPGLOB >= 3) write(u6,*) 'nsym',nsym
call mma_allocate(nbas_A,nsym)
call mma_allocate(nbas_B,nsym)

if (LABB) then
  nsymB = nsym
  do i=1,nSym
    nbas_B(i) = NBASF(i)
  end do
  nbas_totB(1) = 0
  do i=1,nSym
    nbas_totB(1) = nbas_totB(1)+nbas_B(i)
  end do
  if (IPGLOB >= 3) write(u6,*) 'basis functions of mon B'
  do i=1,nsym
    if (IPGLOB >= 3) write(u6,*) nbas_B(i)
  end do
  if (IPGLOB >= 3) write(u6,*) 'total nr B',nbas_totB
  call NameRun('AUXRFIL1')
  call get_iArray('nBas',nBas,1)
  nbas_totAB(1) = nBas(0)
  call NameRun('#Pop')    ! switch back to old RUNFILE
  if (IPGLOB >= 3) write(u6,*) 'total num of basis functions',nbas_totAB
  nbas_totA(1) = nbas_totAB(1)-nbas_totB(1)
  if (IPGLOB >= 3) write(u6,*) 'total basis functions of mon A',nbas_totA
else
  nsymA = nsym
  do i=1,nSym
    nbas_A(i) = NBASF(i)
  end do
  nbas_totA(1) = 0
  do i=1,nSym
    nbas_totA(1) = nbas_totA(1)+nbas_A(i)
  end do
  if (IPGLOB >= 3) write(u6,*) 'basis functions of mon A'
  if (IPGLOB >= 3) write(u6,*) 'nsym',nsym
  do i=1,nsym
    if (IPGLOB >= 3) write(u6,*) nbas_A(i)
  end do
  if (IPGLOB >= 3) write(u6,*) 'total nr A',nbas_totA
  call NameRun('AUXRFIL1')
  call get_iArray('nBas',nBas,1)
  nbas_totAB(1) = nBas(0)
  nbas_totB(1) = nbas_totAB(1)-nbas_totA(1)
  call NameRun('#Pop')    ! switch back to old RUNFILE
  if (IPGLOB >= 3) write(u6,*) 'total num of basis functions',nbas_totAB
end if

! nsym, then nbas, nish, nash for each irrep
call mma_allocate(SymInfo,1+3*nsym,Label='SymInfo')
SymInfo(1) = nsym
do i=1,nsym
  SymInfo(3*i-1) = NBASF(i)
  SymInfo(3*i) = NISH(i)
  SymInfo(3*i+1) = NASH(i)
end do
call Exc_PutI(ExcSymm,0,0,SymInfo,1+3*nsym)
call mma_deallocate(SymInfo)

end subroutine prepsym
