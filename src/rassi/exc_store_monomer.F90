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
! Copyright (C) 2026, Andy Kaiser                                      *
!***********************************************************************

subroutine Exc_Store_Monomer(PROP,ENERGY)
! Monomer RASSI with MONA/MONB, after EIGCTL: store the state energies and
! the full dipole matrix <i|r|j> (all pairs, including the diagonal) of the
! RASSI states in the monomer file, for frenkelexc. PROP is already
! transformed to the basis of the RASSI eigenstates.

use Cntrl, only: ICOMP, NPROP, NSTATE, PNAME
use Exc_IO, only: Exc_PutR, ExcDip, ExcEner
use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Zero
use Definitions, only: wp, iwp, u6

implicit none
real(kind=wp), intent(in) :: PROP(NSTATE,NSTATE,NPROP), ENERGY(NSTATE)
integer(kind=iwp) :: iCmp, iProp, iPrD(3)
real(kind=wp), allocatable :: Dip(:,:,:)

call Exc_PutR(ExcEner,0,0,ENERGY,NSTATE)

! the components of the dipole operator; after inpprc all properties
! 1..NPROP are computed (IPUSED is indexed by the ONEINT label list, not
! by iProp, so it is not used here)
iPrD(:) = 0
do iProp=1,NPROP
  if (PNAME(iProp) /= 'MLTPL  1') cycle
  if ((ICOMP(iProp) >= 1) .and. (ICOMP(iProp) <= 3)) iPrD(ICOMP(iProp)) = iProp
end do
if (all(iPrD(:) == 0)) then
  write(u6,*) ' Exc_Store_Monomer: the dipole matrix (MLTPL 1) is not available;'
  write(u6,*) ' the oscillator strengths of the exciton states cannot be computed.'
  return
end if
if (any(iPrD(:) == 0)) then
  call WarningMessage(1,'Exc_Store_Monomer: dipole components missing.')
  write(u6,*) ' Components x, y, z found (0 = missing, set to zero):',iPrD(:)
end if

call mma_allocate(Dip,NSTATE,NSTATE,3,Label='ExcDip')
Dip(:,:,:) = Zero
do iCmp=1,3
  if (iPrD(iCmp) > 0) Dip(:,:,iCmp) = PROP(:,:,iPrD(iCmp))
end do
call Exc_PutR(ExcDip,0,0,Dip,3*NSTATE**2)
call mma_deallocate(Dip)

end subroutine Exc_Store_Monomer
