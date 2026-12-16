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
! Stand-in for the QCMaquis module qcmaquis_interface, compiled when
! OpenMolcas is configured without DMRG (QCMaquis). Same public names and
! argument lists as the procedures OpenMolcas uses; each stops with a
! message if it is ever called.

#include "compiler_features.h"
#ifndef _DMRG_

#include "macros.fh"

module qcmaquis_interface

use iso_c_binding, only: c_bool, c_double, c_int
use DMRG_Backends, only: Backend_Not_Available
use Constants, only: Zero
use Definitions, only: wp, iwp

implicit none
private

! Higher-order RDM templates for NEVPT2 (same values as the C enum)
integer(kind=c_int), parameter :: TEMPLATE_4RDM = 0, TEMPLATE_TRANSITION_3RDM = 1

public :: qcmaquis_interface_compute_and_store_123rdm_full, qcmaquis_interface_compute_and_store_trans_123rdm_full, &
          qcmaquis_interface_deinit, qcmaquis_interface_delete_chkp, qcmaquis_interface_get_1rdm_full, &
          qcmaquis_interface_get_2rdm_full, qcmaquis_interface_get_3rdm_elements, qcmaquis_interface_get_3rdm_full, &
          qcmaquis_interface_get_4rdm_elements, qcmaquis_interface_get_fock_contracted_4rdm_full, qcmaquis_interface_get_overlap, &
          qcmaquis_interface_get_trans_1rdm_full, qcmaquis_interface_get_trans_2rdm_full, qcmaquis_interface_get_trans_3rdm_full, &
          qcmaquis_interface_init, qcmaquis_interface_init_checkpoint, qcmaquis_interface_measure_and_save_trans3rdm, &
          qcmaquis_interface_optimize, qcmaquis_interface_prepare_hirdm_template, qcmaquis_interface_read_fock_contracted_4rdm, &
          qcmaquis_interface_read_rdm_full, qcmaquis_interface_remove_param, qcmaquis_interface_rotate_rdms, &
          qcmaquis_interface_run_dmrg, qcmaquis_interface_run_starting_guess, qcmaquis_interface_set_param, &
          qcmaquis_interface_set_state, qcmaquis_interface_stdout, qcmaquis_interface_update_integrals, &
          qcmaquis_interface_update_integrals_C, remove_comment, TEMPLATE_4RDM, TEMPLATE_TRANSITION_3RDM

contains

subroutine qcmaquis_interface_compute_and_store_123rdm_full(ket,colMajor)
  integer(kind=c_int), value, intent(in) :: ket
  logical(kind=c_bool), value, intent(in) :: colMajor
  call Backend_Not_Available('QCMaquis','qcmaquis_interface_compute_and_store_123rdm_full')
  unused_var(ket)
  unused_var(colMajor)
end subroutine qcmaquis_interface_compute_and_store_123rdm_full

subroutine qcmaquis_interface_compute_and_store_trans_123rdm_full(ket,bra,colMajor)
  integer(kind=c_int), value, intent(in) :: ket, bra
  logical(kind=c_bool), value, intent(in) :: colMajor
  call Backend_Not_Available('QCMaquis','qcmaquis_interface_compute_and_store_trans_123rdm_full')
  unused_var(ket)
  unused_var(bra)
  unused_var(colMajor)
end subroutine qcmaquis_interface_compute_and_store_trans_123rdm_full

subroutine qcmaquis_interface_deinit()
  ! Called unconditionally at the end of some modules: nothing to clean up
end subroutine qcmaquis_interface_deinit

subroutine qcmaquis_interface_delete_chkp(state)
  integer(kind=iwp), intent(in) :: state
  call Backend_Not_Available('QCMaquis','qcmaquis_interface_delete_chkp')
  unused_var(state)
end subroutine qcmaquis_interface_delete_chkp

subroutine qcmaquis_interface_get_1rdm_full(d1)
  real(kind=wp), intent(inout) :: d1(:,:)
  call Backend_Not_Available('QCMaquis','qcmaquis_interface_get_1rdm_full')
  d1(:,:) = Zero
end subroutine qcmaquis_interface_get_1rdm_full

subroutine qcmaquis_interface_get_2rdm_full(d2)
  real(kind=wp), intent(inout) :: d2(:,:,:,:)
  call Backend_Not_Available('QCMaquis','qcmaquis_interface_get_2rdm_full')
  d2(:,:,:,:) = Zero
end subroutine qcmaquis_interface_get_2rdm_full

subroutine qcmaquis_interface_get_3rdm_full(d3)
  real(kind=wp), intent(inout) :: d3(:,:,:,:,:,:)
  call Backend_Not_Available('QCMaquis','qcmaquis_interface_get_3rdm_full')
  d3(:,:,:,:,:,:) = Zero
end subroutine qcmaquis_interface_get_3rdm_full

function qcmaquis_interface_get_3rdm_elements(bra_neq_ket,slice) result(res)
  logical(kind=iwp), intent(in) :: bra_neq_ket
  integer(kind=iwp), optional, intent(in), target :: slice(2)
  integer(kind=iwp) :: res
  call Backend_Not_Available('QCMaquis','qcmaquis_interface_get_3rdm_elements')
  res = 0
  unused_var(bra_neq_ket)
  if (present(slice)) res = 0
end function qcmaquis_interface_get_3rdm_elements

function qcmaquis_interface_get_4rdm_elements(slice) result(res)
  integer(kind=iwp), optional, intent(in), target :: slice(4)
  integer(kind=iwp) :: res
  call Backend_Not_Available('QCMaquis','qcmaquis_interface_get_4rdm_elements')
  res = 0
  if (present(slice)) res = 0
end function qcmaquis_interface_get_4rdm_elements

subroutine qcmaquis_interface_get_fock_contracted_4rdm_full(epsa,CompressMPS)
  real(kind=c_double), intent(in) :: epsa(:)
  integer(kind=iwp), optional, intent(in) :: CompressMPS
  call Backend_Not_Available('QCMaquis','qcmaquis_interface_get_fock_contracted_4rdm_full')
  unused_var(epsa)
  if (present(CompressMPS)) return
end subroutine qcmaquis_interface_get_fock_contracted_4rdm_full

function qcmaquis_interface_get_overlap(state) result(res)
  integer(kind=iwp), intent(in) :: state
  real(kind=c_double) :: res
  call Backend_Not_Available('QCMaquis','qcmaquis_interface_get_overlap')
  res = Zero
  unused_var(state)
end function qcmaquis_interface_get_overlap

subroutine qcmaquis_interface_get_trans_1rdm_full(d1,ket,bra)
  real(kind=wp), intent(inout) :: d1(:,:)
  integer(kind=iwp), intent(in) :: ket, bra
  call Backend_Not_Available('QCMaquis','qcmaquis_interface_get_trans_1rdm_full')
  d1(:,:) = Zero
  unused_var(ket)
  unused_var(bra)
end subroutine qcmaquis_interface_get_trans_1rdm_full

subroutine qcmaquis_interface_get_trans_2rdm_full(d2,ket,bra)
  real(kind=wp), intent(inout) :: d2(:,:,:,:)
  integer(kind=iwp), intent(in) :: ket, bra
  call Backend_Not_Available('QCMaquis','qcmaquis_interface_get_trans_2rdm_full')
  d2(:,:,:,:) = Zero
  unused_var(ket)
  unused_var(bra)
end subroutine qcmaquis_interface_get_trans_2rdm_full

subroutine qcmaquis_interface_get_trans_3rdm_full(d3,ket,bra)
  real(kind=wp), intent(inout) :: d3(:,:,:,:,:,:)
  integer(kind=iwp), intent(in) :: ket, bra
  call Backend_Not_Available('QCMaquis','qcmaquis_interface_get_trans_3rdm_full')
  d3(:,:,:,:,:,:) = Zero
  unused_var(ket)
  unused_var(bra)
end subroutine qcmaquis_interface_get_trans_3rdm_full

subroutine qcmaquis_interface_init(nel,L,spin,irrep,nsym,L_per_sym,conv_thresh,m,nsweeps,project_name,meas_2rdm,nroots,lroot, &
                                   iroot,thre,weight,nprocs,myrank,initial_occ,sweep_m)
  integer(kind=iwp), intent(in) :: nel, L, spin, irrep, nsym, L_per_sym(nsym), m, nsweeps, nroots, lroot, iroot(lroot)
  real(kind=wp), intent(in) :: conv_thresh, thre, weight(lroot)
  character(len=*), intent(in) :: project_name
  logical(kind=iwp), intent(in) :: meas_2rdm
  integer(kind=iwp), optional, intent(in) :: nprocs, myrank, initial_occ(L,nroots)
  integer(kind=c_int), optional, intent(in), target :: sweep_m(:)
  call Backend_Not_Available('QCMaquis','qcmaquis_interface_init')
  unused_var(nel)
  unused_var(spin)
  unused_var(irrep)
  unused_var(L_per_sym)
  unused_var(conv_thresh)
  unused_var(m)
  unused_var(nsweeps)
  unused_var(_str(project_name))
  unused_var(meas_2rdm)
  unused_var(iroot)
  unused_var(thre)
  unused_var(weight)
  if (present(nprocs) .or. present(myrank) .or. present(initial_occ) .or. present(sweep_m)) return
end subroutine qcmaquis_interface_init

subroutine qcmaquis_interface_init_checkpoint(checkpoint)
  character(len=*), intent(in) :: checkpoint
  call Backend_Not_Available('QCMaquis','qcmaquis_interface_init_checkpoint')
  unused_var(_str(checkpoint))
end subroutine qcmaquis_interface_init_checkpoint

subroutine qcmaquis_interface_measure_and_save_trans3rdm(state,bra_state)
  integer(kind=iwp), intent(in) :: state, bra_state
  call Backend_Not_Available('QCMaquis','qcmaquis_interface_measure_and_save_trans3rdm')
  unused_var(state)
  unused_var(bra_state)
end subroutine qcmaquis_interface_measure_and_save_trans3rdm

subroutine qcmaquis_interface_optimize()
  call Backend_Not_Available('QCMaquis','qcmaquis_interface_optimize')
end subroutine qcmaquis_interface_optimize

subroutine qcmaquis_interface_prepare_hirdm_template(filename,state,tpl,state_j)
  character(len=*), intent(in) :: filename
  integer(kind=iwp), intent(in) :: state
  integer(kind=c_int), intent(in) :: tpl
  integer(kind=iwp), intent(in), optional :: state_j
  call Backend_Not_Available('QCMaquis','qcmaquis_interface_prepare_hirdm_template')
  unused_var(_str(filename))
  unused_var(state)
  unused_var(tpl)
  if (present(state_j)) return
end subroutine qcmaquis_interface_prepare_hirdm_template

subroutine qcmaquis_interface_read_fock_contracted_4rdm(contracted4RDM,rotate)
  real(kind=c_double), intent(out) :: contracted4RDM(*)
  logical(kind=c_bool), value, intent(in) :: rotate
  call Backend_Not_Available('QCMaquis','qcmaquis_interface_read_fock_contracted_4rdm')
  contracted4RDM(1) = Zero
  unused_var(rotate)
end subroutine qcmaquis_interface_read_fock_contracted_4rdm

subroutine qcmaquis_interface_read_rdm_full(ket,bra,rdmPtr,rdmRank,isRotated)
  integer(kind=c_int), value, intent(in) :: ket, bra, rdmRank
  real(kind=c_double), intent(out) :: rdmPtr(*)
  logical(kind=c_bool), value, intent(in) :: isRotated
  call Backend_Not_Available('QCMaquis','qcmaquis_interface_read_rdm_full')
  rdmPtr(1) = Zero
  unused_var(ket)
  unused_var(bra)
  unused_var(rdmRank)
  unused_var(isRotated)
end subroutine qcmaquis_interface_read_rdm_full

subroutine qcmaquis_interface_remove_param(key)
  character(len=*), intent(in) :: key
  call Backend_Not_Available('QCMaquis','qcmaquis_interface_remove_param')
  unused_var(_str(key))
end subroutine qcmaquis_interface_remove_param

subroutine qcmaquis_interface_rotate_rdms(ket,bra,rdmRank,rotMat,doInverseRot)
  integer(kind=c_int), value, intent(in) :: ket, bra, rdmRank
  real(kind=c_double), intent(in) :: rotMat(*)
  logical(kind=c_bool), value, intent(in) :: doInverseRot
  call Backend_Not_Available('QCMaquis','qcmaquis_interface_rotate_rdms')
  unused_var(ket)
  unused_var(bra)
  unused_var(rdmRank)
  unused_var(rotMat(1))
  unused_var(doInverseRot)
end subroutine qcmaquis_interface_rotate_rdms

subroutine qcmaquis_interface_run_dmrg(nstates,d1,d2,spd,entanglement)
  integer(kind=iwp), intent(in) :: nstates
  real(kind=wp), intent(inout), optional :: d1(:,:), d2(:,:), spd(:,:)
  logical(kind=iwp), intent(in), optional :: entanglement
  call Backend_Not_Available('QCMaquis','qcmaquis_interface_run_dmrg')
  unused_var(nstates)
  if (present(d1)) d1(:,:) = Zero
  if (present(d2)) d2(:,:) = Zero
  if (present(spd)) spd(:,:) = Zero
  if (present(entanglement)) return
end subroutine qcmaquis_interface_run_dmrg

subroutine qcmaquis_interface_run_starting_guess(nstates,do_fiedler,do_cideas,fiedler_order_str,hf_occupations)
  integer(kind=iwp), intent(in) :: nstates
  logical(kind=iwp), intent(in) :: do_fiedler, do_cideas
  character(len=:), allocatable, intent(inout) :: fiedler_order_str
  integer(kind=iwp), intent(in), optional :: hf_occupations(*)
  call Backend_Not_Available('QCMaquis','qcmaquis_interface_run_starting_guess')
  unused_var(nstates)
  unused_var(do_fiedler)
  unused_var(do_cideas)
  unused_var(allocated(fiedler_order_str))
  if (present(hf_occupations)) return
end subroutine qcmaquis_interface_run_starting_guess

subroutine qcmaquis_interface_set_param(key,value_)
  character(len=*), intent(in) :: key, value_
  call Backend_Not_Available('QCMaquis','qcmaquis_interface_set_param')
  unused_var(_str(key))
  unused_var(_str(value_))
end subroutine qcmaquis_interface_set_param

subroutine qcmaquis_interface_set_state(state)
  integer(kind=c_int), value, intent(in) :: state
  call Backend_Not_Available('QCMaquis','qcmaquis_interface_set_state')
  unused_var(state)
end subroutine qcmaquis_interface_set_state

subroutine qcmaquis_interface_stdout(filename)
  character(len=*), intent(in) :: filename
  call Backend_Not_Available('QCMaquis','qcmaquis_interface_stdout')
  unused_var(_str(filename))
end subroutine qcmaquis_interface_stdout

subroutine qcmaquis_interface_update_integrals(oneint,twoint,corenergy)
  real(kind=wp), intent(in) :: oneint(*), twoint(*), corenergy
  call Backend_Not_Available('QCMaquis','qcmaquis_interface_update_integrals')
  unused_var(oneint(1))
  unused_var(twoint(1))
  unused_var(corenergy)
end subroutine qcmaquis_interface_update_integrals

subroutine qcmaquis_interface_update_integrals_C(integral_indices,integral_values,size_)
  integer(kind=c_int), intent(in) :: integral_indices(*)
  real(kind=c_double), intent(in) :: integral_values(*)
  integer(kind=c_int), value, intent(in) :: size_
  call Backend_Not_Available('QCMaquis','qcmaquis_interface_update_integrals_C')
  unused_var(integral_indices(1))
  unused_var(integral_values(1))
  unused_var(size_)
end subroutine qcmaquis_interface_update_integrals_C

subroutine remove_comment(instring,comment_string)
  character(len=*), intent(inout) :: instring
  character(len=*), intent(in) :: comment_string
  call Backend_Not_Available('QCMaquis','remove_comment')
  unused_var(_str(instring))
  unused_var(_str(comment_string))
end subroutine remove_comment

end module qcmaquis_interface

#elif ! defined (EMPTY_FILES)

! Some compilers do not like empty files
#include "macros.fh"
dummy_empty_procedure(qcmaquis_interface)

#endif
