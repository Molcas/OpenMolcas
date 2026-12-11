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

subroutine UMP2_Read_Reference(ierr,Message)

use UMP2_Global, only: CAlpha, CBeta, EOrbA, EOrbB, ESCF, nBas, nOccA, nOccB, nOrb, nSym, ReferenceMethod, UMP2_Clean
use stdalloc, only: mma_allocate, mma_deallocate
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(out) :: ierr
character(len=*), intent(out) :: Message
integer(kind=iwp) :: nBasA(1), nCoeff, nFroA(1), nIshA(1), nIshB(1), nOrbA(1)
real(kind=wp), allocatable :: Buffer(:)

ierr = 0
Message = ''

! The reader starts a fresh UMP2 calculation.
! Input options must be parsed after this call.

call UMP2_Clean()

! Relax Method is a required field in the existing MBPT2 driver.
! Require a direct ordinary UHF-SCF reference for this first version.

call Get_cArray('Relax Method',ReferenceMethod,8)

if (ReferenceMethod(1:7) /= 'UHF-SCF') then
  call Fail('UMP2 requires a direct UHF-SCF reference.')
  return
end if

call Get_iScalar('nSym',nSym)

if (nSym /= 1) then
  call Fail('This UMP2 implementation requires C1 symmetry.')
  return
end if

call Get_iArray('nBas',nBasA,1)
call Get_iArray('nOrb',nOrbA,1)
call Get_iArray('nIsh',nIshA,1)

! FinalSCF writes the final beta occupation counts under nIsh_ab.

call Get_iArray('nIsh_ab',nIshB,1)
call Get_iArray('nFro',nFroA,1)
nBas = nBasA(1)
nOrb = nOrbA(1)
nOccA = nIshA(1)
nOccB = nIshB(1)

! As in the existing RdMBPT reader, exclude SCF-frozen orbitals.
! Post-SCF correlation freezing is handled separately.

if (nFroA(1) /= 0) then
  call Fail('Orbitals frozen during SCF are not supported.')
  return
end if

call Get_dScalar('SCF energy',ESCF)

! In C1, retained coefficient columns occupy the leading
! nBas*nOrb entries. FinalSCF can write an nBas*nBas record.

nCoeff = nBas*nOrb

call ReadRealRecord('SCF orbitals',nCoeff,Buffer)

call mma_allocate(CAlpha,nBas,nOrb,Label='UMP2 CAlpha')
CAlpha(:,:) = reshape(Buffer(1:nCoeff),shape(CAlpha,kind=iwp))
call mma_deallocate(Buffer)

call ReadRealRecord('SCF orbitals_ab',nCoeff,Buffer)

call mma_allocate(CBeta,nBas,nOrb,Label='UMP2 CBeta')
CBeta(:,:) = reshape(Buffer(1:nCoeff),shape(CBeta,kind=iwp))
call mma_deallocate(Buffer)

! Orbital-energy records can similarly contain trailing entries.
! Only the retained nOrb energies belong to the MO spaces.

call ReadRealRecord('OrbE',nOrb,Buffer)

call mma_allocate(EOrbA,nOrb,Label='UMP2 EOrbA')
EOrbA(:) = Buffer(1:nOrb)
call mma_deallocate(Buffer)

call ReadRealRecord('OrbE_ab',nOrb,Buffer)

call mma_allocate(EOrbB,nOrb,Label='UMP2 EOrbB')
EOrbB(:) = Buffer(1:nOrb)
call mma_deallocate(Buffer)

contains

subroutine ReadRealRecord(Label,nKeep,Values)

  character(len=*), intent(in) :: Label
  integer(kind=iwp), intent(in) :: nKeep
  real(kind=wp), allocatable, intent(out) :: Values(:)
  integer(kind=iwp) :: nData
  logical(kind=iwp) :: Exists

  call Qpg_dArray(Label,Exists,nData)

  call mma_allocate(Values,max(nData,nKeep),Label='UMP2 read buffer')
  call Get_dArray(Label,Values,nData)

end subroutine ReadRealRecord

subroutine Fail(Text)

  character(len=*), intent(in) :: Text

  ierr = 1
  Message = Text

  ! Discard any partially loaded reference.
  call UMP2_Clean()

end subroutine Fail

end subroutine UMP2_Read_Reference
