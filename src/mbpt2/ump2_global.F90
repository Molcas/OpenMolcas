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

module UMP2_Global

use Constants, only: Zero
use Definitions, only: wp, iwp

implicit none
private

! ---------------------------------------------------------------------
! Shared state for the open-shell MP2 energy implementations.
!
! The C1 UMP2 driver supports conventional stored AO integrals and
! Cholesky vectors in serial and MPI calculations.  Non-C1 references
! are handled by the symmetry-blocked open-shell MP2 driver.
!
! Para_Info remains the source of MPI rank information.  The C1
! Cholesky driver assembles complete replicated transformed vectors
! before the occupied-pair contractions are distributed across ranks.
! ---------------------------------------------------------------------

! Dimensions of the reference.
!
! nBas: number of AO basis functions.
! nOrb: number of retained MOs per spin, excluding basis directions
!       removed during SCF.
!
! These are scalars for the C1 drivers.  The symmetry-blocked path
! maintains its irrep-resolved dimensions separately.
!
! Total occupied-orbital counts, including frozen core.
! nOccA, nOccB
!
! Number of occupied orbitals frozen in each spin space.
!
! Required:
!   0 <= nFro <= min(nOccA,nOccB)
!
! ExplicitFrozen distinguishes an explicit "Frozen = 0" request
! from an input in which no frozen-core choice was supplied.
!
! Correlated occupied and virtual dimensions.
!
! nOA = nOccA - nFro
! nOB = nOccB - nFro
! nVA = nOrb  - nOccA
! nVB = nOrb  - nOccB
!
! Input/reference information.
!
! These flags must be populated and checked by the driver.
! Their default values do not certify a valid calculation.
! iPL, ReferenceMethod, DoCholesky
!
! Minimum allowed absolute orbital-energy denominator, in hartree.
!
! This is an error-detection threshold, not a denominator shift.
! The driver may pass it directly to UMP2_Energy.
! DenTol
!
! Full canonical MO coefficients.
!
! Allocate:
!   CAlpha(nBas,nOrb)
!   CBeta (nBas,nOrb)
!
! First index: AO basis function.
! Second index: canonical MO.
!
! Occupied orbitals precede virtual orbitals in each spin set.
! The reference reader must preserve the correspondence between
! coefficient columns and orbital energies.
!
! Full canonical orbital energies, including frozen occupied orbitals.
!
! Allocate:
!   EOrbA(nOrb)
!   EOrbB(nOrb)
!
! Correlated occupied and virtual orbital energies.
!
! Allocate:
!   EOccA(nOA), EVirA(nVA)
!   EOccB(nOB), EVirB(nVB)
!
! Space construction:
!   EOccA = EOrbA(nFro+1:nOccA)
!   EOccB = EOrbB(nFro+1:nOccB)
!   EVirA = EOrbA(nOccA+1:nOrb)
!   EVirB = EOrbB(nOccB+1:nOrb)
!
! Zero-sized occupied or virtual spaces are permitted.
!
! Energies in hartree.
!
! EAA, EBB, EAB are signed correlation contributions:
!   ECorr = EAA + EBB + EAB
!   ETotal = ESCF + ECorr
!
! EnergyReady must remain false unless evaluation succeeds.
! Zero-initialized energies must not be treated as valid results.

integer(kind=iwp) :: iPL = 0, nBas = 0, nFro = 0, nOA = 0, nOB = 0, nOccA = 0, nOccB = 0, nOrb = 0, nSym = 0, nVA = 0, nVB = 0, &
                     SymFrozen(8) = 0, SymOcc(8,2) = 0
real(kind=wp) :: DenTol = 1.0e-12_wp, EAA = Zero, EAB = Zero, EBB = Zero, ECorr = Zero, ESCF = Zero, ETotal = Zero
logical(kind=iwp) :: DoCholesky = .false., EnergyReady = .false., ExplicitFrozen = .false.
character(len=8) :: ReferenceMethod = ''
real(kind=wp), allocatable :: CAlpha(:,:), CBeta(:,:), EOccA(:), EOccB(:), EOrbA(:), EOrbB(:), EVirA(:), EVirB(:)

public :: CAlpha, CBeta, DenTol, DoCholesky, EAA, EAB, EBB, ECorr, EnergyReady, EOccA, EOccB, EOrbA, EOrbB, ESCF, ETotal, EVirA, &
          EVirB, ExplicitFrozen, iPL, nBas, nFro, nOA, nOB, nOccA, nOccB, nOrb, nSym, nVA, nVB, ReferenceMethod, SymFrozen, &
          SymOcc, UMP2_Clean

contains

subroutine UMP2_Clean()

  use stdalloc, only: mma_deallocate

  ! All module arrays must be allocated through mma_allocate.
  ! The safe option permits cleanup before all arrays exist.

  call mma_deallocate(CAlpha,safe='*')
  call mma_deallocate(CBeta,safe='*')

  call mma_deallocate(EOrbA,safe='*')
  call mma_deallocate(EOrbB,safe='*')

  call mma_deallocate(EOccA,safe='*')
  call mma_deallocate(EOccB,safe='*')
  call mma_deallocate(EVirA,safe='*')
  call mma_deallocate(EVirB,safe='*')

  ! Reset state so a subsequent invocation cannot reuse old values.

  nSym = 0
  nBas = 0
  nOrb = 0

  nOccA = 0
  nOccB = 0
  nFro = 0
  SymFrozen(:) = 0
  SymOcc(:,:) = 0

  nOA = 0
  nOB = 0
  nVA = 0
  nVB = 0

  iPL = 0
  ReferenceMethod = ''
  DoCholesky = .false.
  ExplicitFrozen = .false.

  DenTol = 1.0e-12_wp

  ESCF = Zero
  EAA = Zero
  EBB = Zero
  EAB = Zero
  ECorr = Zero
  ETotal = Zero

  EnergyReady = .false.

end subroutine UMP2_Clean

end module UMP2_Global
