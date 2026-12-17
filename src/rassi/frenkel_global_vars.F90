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

use Constants, only: Zero
use Definitions, only: wp, iwp

implicit none
private

! nsymA, nsymB, nbas_A, nbas_B, nishtA, ...: irreps, basis functions and orbitals of the monomers
! doK:      keyword KCOUL, exchange K = HP + PH (= 2*HP) only, ordinary eigenvalue problem (orthogonal basis)
! SizeCons: keyword SIZE, couplings (and overlap) between the ground state |11> and the excited product
!           states are set to zero (size consistency)
! Kint_*:   state-independent 2e integral blocks in the MO basis for calc_sapt (built once from the
!           Cholesky vectors, freed by free_sapt_integrals)
! doSAPT:   keyword SAPT, print the first-order SAPT exchange energy E(10)exch(S^2) (E_SAPT) for each
!           coupling (with P1EX)
! doS4:     keyword S4OV, compute the fourth-order overlap term S4 (s4.F90) and print S2 and S4 (S2S4)
!           for each coupling (with P1EX)
! DevCoul:  largest deviation between the Coulomb term from the densities in the AO basis and from the
!           densities and orbitals used in calc_sapt (check)
integer(kind=iwp) :: ityp, jtyp, nbas_totA(1), nbas_totAB(1), nbas_totB(1), nsymA, nsymB, nvec, valst
real(kind=wp) :: DevCoul = Zero, E_SAPT = Zero, S2S4(2) = Zero
logical(kind=iwp) :: docoul = .false., doexch = .false., doexcitonics = .false., doK = .false., doS4 = .false., doSAPT = .false., &
                     excl = .false., labb = .false., p1ex = .false., SizeCons = .false.
integer(kind=iwp), allocatable :: nashtA(:), nashtB(:), nbas_A(:), nbas_B(:), nestla(:), nestlb(:), nishtA(:), nishtB(:)
real(kind=wp), allocatable :: CHOAA(:,:,:), CHOAB(:,:,:), CHOBA(:,:,:), CHOBB(:,:,:), E1_AB(:,:), E2_BA(:,:), enucb(:), &
                              Epot1_MO(:,:), Epot2_MO(:,:), Kint_AAAB(:,:,:,:), Kint_AABA(:,:,:,:), Kint_AABB(:,:,:,:), &
                              Kint_ABBA(:,:,:,:), Kint_ABBB(:,:,:,:), Kint_BABB(:,:,:,:), SMO(:,:), vnucb(:)

public :: CHOAA, CHOAB, CHOBA, CHOBB, DevCoul, docoul, doexch, doexcitonics, doK, doS4, doSAPT, E1_AB, E2_BA, E_SAPT, enucb, &
          Epot1_MO, Epot2_MO, excl, free_sapt_integrals, ityp, jtyp, Kint_AAAB, Kint_AABA, Kint_AABB, Kint_ABBA, Kint_ABBB, &
          Kint_BABB, labb, nashtA, nashtB, nbas_A, nbas_B, nbas_totA, nbas_totAB, nbas_totB, nestla, nestlb, nishtA, nishtB, &
          nsymA, nsymB, nvec, p1ex, S2S4, SizeCons, SMO, valst, vnucb

contains

subroutine free_sapt_integrals()

  use stdalloc, only: mma_deallocate

  call mma_deallocate(Kint_AABA,safe='*')
  call mma_deallocate(Kint_AAAB,safe='*')
  call mma_deallocate(Kint_ABBB,safe='*')
  call mma_deallocate(Kint_BABB,safe='*')
  call mma_deallocate(Kint_AABB,safe='*')
  call mma_deallocate(Kint_ABBA,safe='*')

end subroutine free_sapt_integrals

end module frenkel_global_vars
