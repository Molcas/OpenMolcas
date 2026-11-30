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
! Copyright (C) 2002, Mark A. Watson                                   *
!***********************************************************************
! fmm_driver:
! General module for driving multipole method calculations.

module fmm_driver

use fmm_global_paras, only: ALL_MOMENTS, ELECTRONIC_ONLY, GFC_FMM, NUCLEAR_ONLY, raw_mm_data, scheme_paras
use fmm_utils, only: fmm_quit
use Constants, only: Zero
use Definitions, only: wp, iwp, u6

implicit none
private

! The multipole potential
real(kind=wp), pointer :: Vff(:,:)
! The (modified) multipole expansions
type(raw_mm_data) :: LHS_mms, RHS_mms

public :: fmm_build_J_matrix, fmm_get_multipole_potential

contains

!-------------------------------------------------------------------------------

subroutine fmm_init_driver(scheme,dens)

  use fmm_qlm_builder, only: fmm_get_raw_qlm
  use fmm_aux_qlm_builder, only: fmm_get_aux_qlm

  type(scheme_paras), intent(inout) :: scheme
  real(kind=wp), intent(in) :: dens(:,:)

  nullify(Vff)

  ! Get basic multipole data
  call fmm_get_raw_qlm(scheme,dens,LHS_mms,RHS_mms)
  ! Now ensure appropriate prefactors, normalisation and packing
  call fmm_get_aux_qlm(scheme,LHS_mms,RHS_mms)
  ! Allocate the far field potential
  call fmm_allocate_Vff(scheme)

end subroutine fmm_init_driver

!-------------------------------------------------------------------------------

subroutine fmm_free_driver()

  use fmm_qlm_builder, only: fmm_deallocate_qlm

  deallocate(Vff)
  nullify(Vff)
  call fmm_deallocate_qlm(LHS_mms,RHS_mms)

end subroutine fmm_free_driver

!-------------------------------------------------------------------------------

subroutine fmm_allocate_Vff(scheme)

  type(scheme_paras), intent(in) :: scheme
  integer(kind=iwp) :: alloc_error, lm_dim, mms_dim

  if (.not. associated(LHS_mms%paras)) call fmm_quit('mms ptrs not set in fmm_driver!')
  if (associated(Vff)) call fmm_quit('Vff should NOT be allocated already!')

  mms_dim = size(LHS_mms%paras)
  ! Note we shouldn't use this array for translated, BOXED potentials
  lm_dim = (1+scheme%raw_LMAX)**2
  if (scheme%job_type == GFC_FMM) lm_dim = 1

  write(u6,*) 'Vff: Attempting to allocate',max(1,lm_dim*mms_dim*8/1000000),'MB of memory...'
  allocate(Vff(lm_dim,mms_dim),stat=alloc_error)
  if (alloc_error /= 0) write(u6,*) '... Failed!'

  ! Must zero out since Vff is built additively in general
  Vff(:,:) = Zero

end subroutine fmm_allocate_Vff

!-------------------------------------------------------------------------------

subroutine fmm_get_J_via_raw_potentials(scheme,dens,J_matrix,energy,txt)

  use fmm_Vff_driver, only: fmm_get_Vff
  use fmm_J_builder, only: fmm_get_E_from_pkd_Vff, fmm_get_E_from_Vff, fmm_get_J_from_pkd_Vff, fmm_get_J_from_Vff
  use fmm_qlm_utils, only: fmm_factor_in_dens

  type(scheme_paras), intent(inout) :: scheme
  real(kind=wp), intent(in) :: dens(:,:)
  real(kind=wp), intent(out) :: J_matrix(:,:), energy
  character(len=*), intent(out) :: txt

  ! We only have the density on RHS when getting J-matrix
  ! via far-field potential
  scheme%LHS_dens = .false.
  scheme%RHS_dens = .true.

  ! Prepare moments and allocate potential
  call fmm_init_driver(scheme,dens)
  ! Get potential
  call fmm_get_Vff(scheme,LHS_mms%paras,RHS_mms,Vff)

  ! Get J-matrix
  J_matrix(:,:) = Zero
  energy = Zero
  if (scheme%pack_LHS) then
    call fmm_get_J_from_pkd_Vff(scheme,LHS_mms,Vff,J_matrix)
    ! Get energy after factoring in density to LHS
    call fmm_factor_in_dens(LHS_mms%dens,LHS_mms%qlm_T)
    call fmm_get_E_from_pkd_Vff(scheme,LHS_mms,Vff,energy,txt)
  else
    call fmm_get_J_from_Vff(scheme,LHS_mms,Vff,J_matrix)
    ! Get energy after factoring in density to LHS
    call fmm_factor_in_dens(LHS_mms%dens,LHS_mms%qlm_T)
    call fmm_get_E_from_Vff(scheme,LHS_mms,Vff,energy,txt)
  end if

  call fmm_free_driver()

end subroutine fmm_get_J_via_raw_potentials

!-------------------------------------------------------------------------------

subroutine fmm_build_J_matrix(n_el,dens,J_matrix)

  use fmm_stats, only: fmm_print_stats
  use fmm_scheme_builder, only: fmm_get_scheme
  use fmm_utils, only: fmm_second, TIMTXT

  character(len=6), intent(in) :: n_el
  real(kind=wp), intent(in) :: dens(:,:)
  real(kind=wp), intent(out) :: J_matrix(:,:)
  real(kind=wp) :: energy, T0, TTOT
  character(len=36) :: E_text
  type(scheme_paras), pointer :: scheme

  T0 = fmm_second()

  call fmm_get_scheme(scheme)

  select case (n_el)
    case ('ONE_EL')
      call fmm_quit('nuclear moments not available!')
      scheme%LHS_mm_range = ELECTRONIC_ONLY
      scheme%RHS_mm_range = NUCLEAR_ONLY
    case ('TWO_EL')
      scheme%LHS_mm_range = ELECTRONIC_ONLY
      scheme%RHS_mm_range = ELECTRONIC_ONLY
    case ('FULL_J')
      call fmm_quit('nuclear moments not available!')
      scheme%LHS_mm_range = ELECTRONIC_ONLY
      scheme%RHS_mm_range = ALL_MOMENTS
    case default
      call fmm_quit('require 1, 2, or full J_matrix build!')
  end select

  call fmm_get_J_via_raw_potentials(scheme,dens,J_matrix,energy,E_text)
  write(u6,'(1X,A," = ",ES20.12)') E_text,energy

  TTOT = fmm_second()-T0
  call TIMTXT('>>> TIME USED in fmm_get_J_matrix',TTOT,u6)
  call fmm_print_stats()

end subroutine fmm_build_J_matrix

!-------------------------------------------------------------------------------
! Note that the potential returned by this routine can only be
! contracted with appropriately scaled multipole moments

subroutine fmm_get_multipole_potential(mode,dens,potential)

  use fmm_stats, only: fmm_print_stats
  use fmm_scheme_builder, only: fmm_get_scheme
  use fmm_boundary, only: fmm_opt_near_field
  use fmm_Vff_driver, only: fmm_get_Vff
  use fmm_utils, only: fmm_second, TIMTXT

  integer(kind=iwp), intent(in) :: mode
  real(kind=wp), intent(in) :: dens(:,:)
  real(kind=wp), intent(out) :: potential(:,:)
  integer(kind=iwp) :: lmdim
  real(kind=wp) :: T0, TTOT
  type(scheme_paras), pointer :: scheme

  T0 = fmm_second()

  call fmm_get_scheme(scheme)

  scheme%LHS_mm_range = NUCLEAR_ONLY
  scheme%RHS_mm_range = ELECTRONIC_ONLY
  scheme%LHS_dens = .false.
  scheme%RHS_dens = .true.
  scheme%pack_LHS = .false.

  ! Prepare moments and allocate potential
  call fmm_init_driver(scheme,dens)

  ! Test if we can skip the near-field interactions
  if (mode == GFC_FMM) call fmm_opt_near_field(scheme,LHS_mms%paras,RHS_mms%paras)

  ! Get potential
  call fmm_get_Vff(scheme,LHS_mms%paras,RHS_mms,Vff)

  ! Note we assume here that the LHS hasn't been rearranged
  lmdim = size(potential,1)
  if (size(potential,2) /= size(Vff,2)) call fmm_quit('bounds: potential')
  potential(:,:) = Vff(1:lmdim,:)

  call fmm_free_driver()

  TTOT = fmm_second()-T0
  call TIMTXT('>>> TIME USED in fmm_get_multipole_potential',TTOT,u6)
  call fmm_print_stats()

end subroutine fmm_get_multipole_potential

!-------------------------------------------------------------------------------

end module fmm_driver
