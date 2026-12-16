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
! Copyright (C) 2026, Roland Lindh                                     *
!***********************************************************************
! Stand-in for the QCMaquis module qcmaquis_interface_cfg, compiled when
! OpenMolcas is configured without DMRG (QCMaquis). It declares the same
! configuration data so that OpenMolcas code compiles unchanged; none of
! it is used unless QCMaquis is selected, which the input then refuses.

#include "compiler_features.h"
#ifndef _DMRG_

module qcmaquis_interface_cfg

use Constants, only: Zero
use Definitions, only: wp, iwp

implicit none
private

type dmrg_par
  integer(kind=iwp) :: M = 2000
  integer(kind=iwp) :: num_sweeps = 999999
  real(kind=wp) :: conv_thresh = 1.0e-9_wp
  integer(kind=iwp) :: L = 0
  character(len=256) :: project_name = ''
  character(len=512) :: currdir = ''
  character(len=512) :: workdir = ''
  integer(kind=iwp) :: nactel = 0
  integer(kind=iwp) :: ms2 = 0
end type dmrg_par

type qcm_warmup
  logical(kind=iwp) :: doCIDEAS = .false.
  logical(kind=iwp) :: doFiedler = .false.
end type qcm_warmup

type type_host_settings
  logical(kind=iwp) :: runs_parallel = .false.
  integer(kind=iwp) :: myrank = 0
  integer(kind=iwp) :: nprocs = 1
  character(len=7) :: dmrg_host_program = 'molcas'
end type type_host_settings

type type_symmetry
  integer(kind=iwp) :: nirrep = 0
  integer(kind=iwp) :: multiplication_table(8,8) = 0
end type type_symmetry

type type_input
  character(len=500), allocatable :: qcmaquis_input(:)
  integer(kind=iwp) :: nr_qcmaquis_input_lines = -1
end type type_input

type type_dmrgfiles
  character(len=256), allocatable :: qcmaquis_checkpoint_file(:)
end type type_dmrgfiles

type type_state
  integer(kind=iwp) :: irefsm = 0
  integer(kind=iwp) :: nactel = 0
  integer(kind=iwp) :: ms2 = 0
  integer(kind=iwp) :: nroot = 0
  integer(kind=iwp) :: maxroot = 0
  integer(kind=iwp), allocatable :: iroot(:)
  real(kind=wp), allocatable :: weight(:)
end type type_state

type type_orbital_space
  integer(kind=iwp) :: nash(8) = 0
  integer(kind=iwp), allocatable :: initial_occ(:,:)
end type type_orbital_space

type type_energy
  real(kind=wp) :: rdm = Zero
  real(kind=wp) :: dmrg = Zero
  real(kind=wp), allocatable :: dmrg_state_specific(:)
  real(kind=wp), allocatable :: max_truncW(:)
  integer(kind=iwp), allocatable :: num_sweeps(:)
  integer(kind=iwp), allocatable :: bond_dim(:)
end type type_energy

type external_PARAMETER
  integer(kind=iwp) :: nalpha = 0
  integer(kind=iwp) :: nbeta = 0
  integer(kind=iwp) :: irrep = 0
  integer(kind=iwp) :: maxroot = 0
  logical(kind=iwp) :: MPSrotated = .false.
end type external_PARAMETER

type(dmrg_par), save :: qcmaquis_param
type(qcm_warmup), save :: dmrg_warmup
real(kind=wp), save :: E_threshold = Zero
type(type_host_settings), save :: dmrg_host_program_settings
type(type_symmetry), save :: dmrg_symmetry
type(type_input), save :: dmrg_input
type(type_dmrgfiles), save :: dmrg_file
type(type_state), save :: dmrg_state
type(type_orbital_space), save :: dmrg_orbital_space
type(type_energy), save :: dmrg_energy
type(external_PARAMETER), save :: dmrg_external

public :: dmrg_energy, dmrg_external, dmrg_file, dmrg_host_program_settings, dmrg_input, dmrg_orbital_space, dmrg_par, dmrg_state, &
          dmrg_symmetry, dmrg_warmup, E_threshold, external_PARAMETER, qcm_warmup, qcmaquis_param, type_dmrgfiles, type_energy, &
          type_host_settings, type_input, type_orbital_space, type_state, type_symmetry

end module qcmaquis_interface_cfg

#elif ! defined (EMPTY_FILES)

! Some compilers do not like empty files
#include "macros.fh"
dummy_empty_procedure(qcmaquis_interface_cfg)

#endif
