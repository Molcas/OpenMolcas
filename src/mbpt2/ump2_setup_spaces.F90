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
! Copyright (C) 2026, Okan Koeksal                                     *
!***********************************************************************

subroutine UMP2_Setup_Spaces(ierr,Message)

use UMP2_Global, only: EnergyReady, EOccA, EOccB, EOrbA, EOrbB, EVirA, EVirB, ExplicitFrozen, nFro, nOA, nOB, nOccA, nOccB, nOrb, &
                       nVA, nVB
use stdalloc, only: mma_allocate, mma_deallocate
use Definitions, only: iwp

implicit none
integer(kind=iwp), intent(out) :: ierr
character(len=*), intent(out) :: Message

ierr = 0
Message = ''

! Any previous energy becomes invalid when spaces are rebuilt.

EnergyReady = .false.

call mma_deallocate(EOccA,safe='*')
call mma_deallocate(EOccB,safe='*')
call mma_deallocate(EVirA,safe='*')
call mma_deallocate(EVirB,safe='*')

nOA = 0
nOB = 0
nVA = 0
nVB = 0

if (.not. ExplicitFrozen) then
  ierr = 1
  Message = 'Specify Frozen explicitly, including Frozen = 0.'
  return
end if

if ((nFro < 0) .or. (nFro > min(nOccA,nOccB))) then
  ierr = 1
  Message = 'Frozen count must lie between zero and min(Nalpha,Nbeta).'
  return
end if

! Freeze the lowest nFro occupied orbitals in each spin set.
! Frozen occupied orbitals never become virtual orbitals.

nOA = nOccA-nFro
nOB = nOccB-nFro

nVA = nOrb-nOccA
nVB = nOrb-nOccB

call mma_allocate(EOccA,nOA,Label='UMP2 EOccA')
call mma_allocate(EOccB,nOB,Label='UMP2 EOccB')
call mma_allocate(EVirA,nVA,Label='UMP2 EVirA')
call mma_allocate(EVirB,nVB,Label='UMP2 EVirB')

! Empty spaces are valid, for example the beta occupied space
! for a one-electron alpha-spin reference.

if (nOA > 0) EOccA(:) = EOrbA(nFro+1:nOccA)
if (nOB > 0) EOccB(:) = EOrbB(nFro+1:nOccB)

if (nVA > 0) EVirA(:) = EOrbA(nOccA+1:nOrb)
if (nVB > 0) EVirB(:) = EOrbB(nOccB+1:nOrb)

end subroutine UMP2_Setup_Spaces
