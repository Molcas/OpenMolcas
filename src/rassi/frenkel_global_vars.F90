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
! Copyright (C) 2022,2026, Andy Kaiser                                 *
!***********************************************************************

module frenkel_global_vars

use Definitions, only: wp, iwp

implicit none
private

! nsymA, nsymB, nbas_A, nbas_B, nishtA, ...: irreps, basis functions and orbitals of the monomers
! doK:      keyword KCOUL, exchange K = HP + PH (= 2*HP) only, ordinary eigenvalue problem (orthogonal basis)
! SizeCons: keyword SIZE, couplings (and overlap) between the ground state |11> and the excited product
!           states are set to zero (size consistency)
! Kint_*:   state-independent 2e integral blocks in the MO basis for calc_sapt (built once from the
!           Cholesky vectors, freed by free_sapt_integrals)
! DevCoul:  largest deviation between the Coulomb term from the densities in the AO basis and from the
!           densities and orbitals used in calc_sapt (check)
integer(kind=iwp) :: ityp, jtyp, nbas_totA(1), nbas_totAB(1), nbas_totB(1), nsymA, nsymB, nvec, valst
logical(kind=iwp) :: docoul = .false., doexch = .false., doexcitonics = .false., doK = .false., excl = .false., &
                     labb = .false., p1ex = .false., SizeCons = .false.
real(kind=wp) :: DevCoul = 0.0_wp
integer(kind=iwp), allocatable :: nashtA(:), nashtB(:), nbas_A(:), nbas_B(:), nestla(:), nestlb(:), nishtA(:), nishtB(:)
real(kind=wp), allocatable :: CHOAA(:,:,:), CHOAB(:,:,:), CHOBA(:,:,:), CHOBB(:,:,:), E1_AB(:,:), E2_BA(:,:), enucb(:), &
                              Epot1_MO(:,:), Epot2_MO(:,:), Kint_AAAB(:,:,:,:), Kint_AABA(:,:,:,:), Kint_AABB(:,:,:,:), &
                              Kint_ABBA(:,:,:,:), Kint_ABBB(:,:,:,:), Kint_BABB(:,:,:,:), SMO(:,:), vnucb(:)

public :: CHOAA, CHOAB, CHOBA, CHOBB, DevCoul, docoul, doexch, doexcitonics, doK, E1_AB, E2_BA, enucb, Epot1_MO, Epot2_MO, excl, &
          free_sapt_integrals, ityp, jtyp, Kint_AAAB, Kint_AABA, Kint_AABB, Kint_ABBA, Kint_ABBB, Kint_BABB, labb, nashtA, &
          nashtB, nbas_A, nbas_B, nbas_totA, nbas_totAB, nbas_totB, nestla, nestlb, nishtA, nishtB, nsymA, nsymB, nvec, &
          p1ex, SizeCons, SMO, valst, vnucb

contains

subroutine free_sapt_integrals()

  use stdalloc, only: mma_deallocate

  if (allocated(Kint_AABA)) call mma_deallocate(Kint_AABA)
  if (allocated(Kint_AAAB)) call mma_deallocate(Kint_AAAB)
  if (allocated(Kint_ABBB)) call mma_deallocate(Kint_ABBB)
  if (allocated(Kint_BABB)) call mma_deallocate(Kint_BABB)
  if (allocated(Kint_AABB)) call mma_deallocate(Kint_AABB)
  if (allocated(Kint_ABBA)) call mma_deallocate(Kint_ABBA)

end subroutine free_sapt_integrals

end module frenkel_global_vars
