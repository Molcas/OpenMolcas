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
! Copyright (C) Stefan Knecht                                          *
!               Yingjin Ma                                             *
!               Leon Freitag                                           *
!               2026, Roland Lindh                                     *
!***********************************************************************
!  QCMaquis_Solver
!
!> @brief
!>   QCMaquis DMRG as an RDM_CI_solver_t.
!>
!> @details
!> The QCMaquis interface returns the RDMs of all roots right after the
!> DMRG run, so they are kept in memory (d1all, d2all, spd1all) until the
!> CI step has saved them. The spin density and entanglement data are
!> only computed at the final iteration (or always with CIONLY).
!***********************************************************************

#include "macros.fh"

module QCMaquis_Solver

use RDM_CI_Solver, only: RDM_CI_solver_t
use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Zero
use Definitions, only: wp, iwp

implicit none
private

type, extends(RDM_CI_solver_t) :: QCMaquis_solver_t
contains
  procedure :: prepare => QCM_Prepare
  procedure :: solve => QCM_Solve
  procedure :: state_rdms => QCM_State_RDMs
  procedure :: rf_state_rdms => QCM_RF_State_RDMs
  procedure :: after_rdms => QCM_After_RDMs
  procedure :: rf_reference => QCM_RF_Reference
  procedure :: rf_overlap => QCM_RF_Overlap
  procedure :: rf_store => QCM_RF_Store
end type QCMaquis_solver_t

! RDMs of all roots from the last DMRG run
real(kind=wp), allocatable :: d1all(:,:), d2all(:,:), spd1all(:,:)
logical(kind=iwp) :: doEntanglement = .false.

public :: QCMaquis_solver_t

contains

subroutine QCM_Prepare(this,IFINAL)
  use input_ras, only: Key
  use rasscf_global, only: lRoots, NACPAR, NACPR2, twordm_qcm
  class(QCMaquis_solver_t), intent(in) :: this
  integer(kind=iwp), intent(in) :: IFINAL
  ! Calculate entanglement and spin densities only in the last iteration,
  ! i.e. only for IFINAL == 2 if we do DMRG-SCF, otherwise always
  doEntanglement = merge(.true.,IFINAL == 2,Key('CION'))
  call mma_allocate(d1all,NACPAR,lRoots,Label='d1all')
  d1all(:,:) = Zero
  if (twordm_qcm) then
    call mma_allocate(d2all,NACPR2,lRoots,Label='d2all')
    d2all(:,:) = Zero
  end if
  if (doEntanglement) then
    call mma_allocate(spd1all,NACPAR,lRoots,Label='spd1all')
    spd1all(:,:) = Zero
  end if
  unused_var(this)
end subroutine QCM_Prepare

subroutine QCM_Solve(this,IFINAL,TUVX,Skipped)
  use qcmaquis_interface, only: qcmaquis_interface_run_dmrg, qcmaquis_interface_run_starting_guess, qcmaquis_interface_set_param, &
                                qcmaquis_interface_update_integrals
  use qcmaquis_interface_cfg, only: dmrg_energy, dmrg_orbital_space, dmrg_warmup, qcmaquis_param
  use qcmaquis_interface_utility_routines, only: fiedlerorder_length, qcmaquis_interface_fcidump
  use wadr, only: FMO
  use Orbital_Spaces, only: NASH
  use rasscf_global, only: DOFCIDump, Emy, Ener, iPCMRoot, ITER, lRoots, NACPAR, NACPR2, nRoots, RF1, RF2, twordm_qcm
  use Definitions, only: u6
  class(QCMaquis_solver_t), intent(in) :: this
  integer(kind=iwp), intent(in) :: IFINAL
  real(kind=wp), intent(inout) :: TUVX(*)
  logical(kind=iwp), intent(out) :: Skipped
  integer(kind=iwp) :: ilen, jRoot
  character(len=:), allocatable :: fiedler_order_str
  logical(kind=iwp), external :: PCM_On

  Skipped = .false.

  ! update integrals for QCMaquis
  call qcmaquis_interface_update_integrals(FMO,tuvx,emy)

  ! Fiedler order/CI-DEAS run
  if (dmrg_warmup%dofiedler .or. dmrg_warmup%docideas) then
    ! allocate string where Fiedler ordering will be returned with the correct length
    ilen = fiedlerorder_length(qcmaquis_param%L)
    allocate(character(len=ilen) :: fiedler_order_str)
    fiedler_order_str(:) = ' '

    ! if HF guess is present, use it (required for CI-DEAS)
    ! If not, error handling should be done in QCMaquis
    ! pass the HF occupation as 1D array to QCMaquis
    if (sum(dmrg_orbital_space%initial_occ) > 0) then
      call qcmaquis_interface_run_starting_guess(nRoots,dmrg_warmup%dofiedler,dmrg_warmup%docideas,fiedler_order_str, &
                                                 reshape(dmrg_orbital_space%initial_occ,[1,sum(nash)*nroots]))
    else
      call qcmaquis_interface_run_starting_guess(nRoots,dmrg_warmup%dofiedler,dmrg_warmup%docideas,fiedler_order_str)
    end if

    if (dmrg_warmup%dofiedler) call qcmaquis_interface_set_param('orbital_order',fiedler_order_str)
    write(u6,*) 'Fiedler orbital ordering: '//fiedler_order_str

    dmrg_warmup%dofiedler = .false.
    dmrg_warmup%docideas = .false.
    if (allocated(fiedler_order_str)) deallocate(fiedler_order_str)
  end if

  if (dofcidump) then
    ! Produce a FCIDUMP file
    ! TODO:
    ! We already have the fcidump module in rasscf, which is called elsewhere
    ! so ensure the compatibility of the FCIDUMP files produced by this module
    ! and remove the code below
    call qcmaquis_interface_fcidump(FMO,tuvx,emy)
    call Free_RDMs()
    Skipped = .true.
    return
  end if

  ! Get also the spin density at the last iteration
  if (doEntanglement) then
    if (twordm_qcm) then
      call qcmaquis_interface_run_dmrg(nstates=lroots,d1=d1all,d2=d2all,spd=spd1all,entanglement=doEntanglement)
    else
      call qcmaquis_interface_run_dmrg(nstates=lroots,d1=d1all,spd=spd1all,entanglement=doEntanglement)
    end if
  else
    if (twordm_qcm) then
      call qcmaquis_interface_run_dmrg(nstates=lroots,d1=d1all,d2=d2all,entanglement=doEntanglement)
    else
      call qcmaquis_interface_run_dmrg(nstates=lroots,d1=d1all,entanglement=doEntanglement)
    end if
  end if

  ! For PCM calculations: copy RDMs for the PCM root
  if (PCM_On()) then
    rf1(1:NACPAR) = d1all(:,ipcmroot)
    if (twordm_qcm) rf2(1:NACPR2) = d2all(:,ipcmroot)
  end if
  ! Keep the root energies
  do jRoot=1,lRoots
    ENER(jRoot,ITER) = dmrg_energy%dmrg_state_specific(jroot)
  end do
  unused_var(this)
  unused_var(IFINAL)
end subroutine QCM_Solve

subroutine QCM_State_RDMs(this,jRoot,D,DS,P,PA)
  use rasscf_global, only: NAC, NACPAR, NACPR2, twordm_qcm
  use PrintLevel, only: INSANE
  use output_ras, only: IPRLOC
  class(QCMaquis_solver_t), intent(in) :: this
  integer(kind=iwp), intent(in) :: jRoot
  real(kind=wp), intent(inout) :: D(*), DS(*), P(*), PA(*)
  ! 1,2-RDMs from the DMRG calculation -- Stefan/Yingjin
  D(1:NACPAR) = d1all(:,jroot)
  if (twordm_qcm) P(1:NACPR2) = d2all(:,jroot)
  ! spin density only at the last iteration; no antisymmetric 2-RDM
  if (doEntanglement) DS(1:NACPAR) = spd1all(:,jroot)
  if (IPRLOC(3) >= INSANE) then
    call TRIPRT('D after  DMRG',' ',D,NAC)
    call TRIPRT('DS after DMRG',' ',DS,NAC)
    call TRIPRT('P after  DMRG',' ',P,NACPAR)
    call TRIPRT('PA after DMRG',' ',PA,NACPAR)
  end if
  unused_var(this)
end subroutine QCM_State_RDMs

!> RDMs of the PCM root saved from the previous DMRG run (RF1, RF2).
!> The spin density is only computed in the last iteration, so it is zero.
subroutine QCM_RF_State_RDMs(this,jRoot,D,DS,P,PA)
  use rasscf_global, only: NACPAR, NACPR2, RF1, RF2, twordm_qcm
  class(QCMaquis_solver_t), intent(in) :: this
  integer(kind=iwp), intent(in) :: jRoot
  real(kind=wp), intent(inout) :: D(*), DS(*), P(*), PA(*)
  D(1:NACPAR) = rf1(1:NACPAR)
  if (twordm_qcm) P(1:NACPR2) = rf2(1:NACPR2)
  unused_var(this)
  unused_var(jRoot)
  unused_var(DS(1))
  unused_var(PA(1))
end subroutine QCM_RF_State_RDMs

subroutine QCM_After_RDMs(this,IFINAL)
  use qcmaquis_interface_cfg, only: dmrg_file
#ifdef _HDF5_
  use mh5, only: mh5_put_dset
  use RASWfn, only: wfn_dmrg_checkpoint
#endif
  class(QCMaquis_solver_t), intent(in) :: this
  integer(kind=iwp), intent(in) :: IFINAL
#ifdef _HDF5_
  call mh5_put_dset(wfn_dmrg_checkpoint,dmrg_file%qcmaquis_checkpoint_file)
#endif
  call Free_RDMs()
  unused_var(this)
  unused_var(IFINAL)
end subroutine QCM_After_RDMs

subroutine Free_RDMs()
  call mma_deallocate(d1all,safe='*')
  call mma_deallocate(d2all,safe='*')
  call mma_deallocate(spd1all,safe='*')
end subroutine Free_RDMs

!> Check whether the RF target h5 file exists (needed at this point for
!> numerical gradient calculations); the overlap with the reference is
!> computed by QCMaquis, so no reference vector is needed.
subroutine QCM_RF_Reference(this,Compare,RF,rNorm)
  use Constants, only: One
  class(QCMaquis_solver_t), intent(in) :: this
  logical(kind=iwp), intent(in) :: Compare
  real(kind=wp), intent(inout) :: RF(*)
  real(kind=wp), intent(out) :: rNorm
  logical(kind=iwp) :: rfh5DMRG
  call f_inquire('rf.results_state.h5',rfh5DMRG)
  if (.not. rfh5DMRG) call Copy_RF_State()
  rNorm = One
  unused_var(this)
  unused_var(Compare)
end subroutine QCM_RF_Reference

function QCM_RF_Overlap(this,i,RF) result(q)
  use qcmaquis_interface, only: qcmaquis_interface_get_overlap
  class(QCMaquis_solver_t), intent(in) :: this
  integer(kind=iwp), intent(in) :: i
  real(kind=wp), intent(in) :: RF(*)
  real(kind=wp) :: q
  q = abs(qcmaquis_interface_get_overlap(i))
  unused_var(this)
  unused_var(RF(1))
end function QCM_RF_Overlap

subroutine QCM_RF_Store(this,RF)
  class(QCMaquis_solver_t), intent(in) :: this
  real(kind=wp), intent(inout) :: RF(*)
  call Copy_RF_State()
  unused_var(this)
  unused_var(RF(1))
end subroutine QCM_RF_Store

!> Copy the current target wave function (MPS of the RF root) to the
!> local reference wave function
subroutine Copy_RF_State()
  use qcmaquis_interface_utility_routines, only: file_name_generator
  use rasscf_global, only: iPCMRoot
  integer(kind=iwp) :: iErr
  character(len=2300) :: maquis_name_results, maquis_name_states
  maquis_name_states = ''
  maquis_name_results = ''
  call file_name_generator(IPCMROOT-1,'checkpoint_state.','.h5',maquis_name_states)
  call file_name_generator(IPCMROOT-1,'results_state.','.h5',maquis_name_results)
  call systemf('cp -f '//trim(maquis_name_results)//' rf.results_state.h5',iErr)
  if (iErr == 0) call systemf('rm -rf rf.checkpoint_state.h5',iErr)
  if (iErr == 0) call systemf('cp -r '//trim(maquis_name_states)//' rf.checkpoint_state.h5',iErr)
end subroutine Copy_RF_State

end module QCMaquis_Solver
