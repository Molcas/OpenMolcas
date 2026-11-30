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
!>   The QCMaquis DMRG code (M. Reiher group) behind the AS_Solver
!>   interface.
!>
!> @details
!> The options (RGINput / DMRGSettings) are QCMaquis parameters, passed
!> on unchanged; nsweeps and max_bond_dimension (or
!> sweep_bond_dimensions) are required. In addition
!>   donotdelete = 1   keeps the MPS checkpoints of an earlier run
!>                     (otherwise they are deleted before the first run).
!> The QCMaquis interface returns the RDMs of all states right after a
!> run; they are kept until the next run.
!***********************************************************************

#include "macros.fh"

module QCMaquis_Solver

use AS_Solver, only: AS_Info_t, AS_Is_True, AS_Line_Len, AS_Option_Pairs, AS_Problem_t, AS_Solver_t
use Index_Functions, only: nTri_Elem
use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Zero
use Definitions, only: wp, iwp, u6

implicit none
private

type, extends(AS_Solver_t) :: QCMaquis_Solver_t
  logical(kind=iwp) :: Keep_Checkpoints = .false., Has_Run = .false.
  !> RDMs of all states from the last run
  real(kind=wp), allocatable :: d1all(:,:), d2all(:,:), spd1all(:,:)
  integer(kind=iwp), allocatable :: Target_State(:)
contains
  procedure :: setup => QCM_Setup
  procedure :: solve => QCM_Solve
  procedure :: state_rdms => QCM_State_RDMs
  procedure :: label => QCM_Label
  procedure :: print_settings => QCM_Print_Settings
  procedure :: energy_tolerance => QCM_Energy_Tolerance
  procedure :: has_reference => QCM_Has_Reference
  procedure :: reference_overlap => QCM_Reference_Overlap
  procedure :: store_reference => QCM_Store_Reference
  procedure :: has_state_files => QCM_Yes
  procedure :: state_file => QCM_State_File
  procedure :: finalize => QCM_Finalize
end type QCMaquis_Solver_t

public :: QCMaquis_Solver_t

contains

subroutine QCM_Setup(this,Problem,Options,iRc)
  use qcmaquis_interface, only: qcmaquis_interface_init, qcmaquis_interface_set_param, qcmaquis_interface_stdout, remove_comment
  use qcmaquis_interface_cfg, only: dmrg_input, qcmaquis_param
# ifdef _MOLCAS_MPP_
  use Para_Info, only: mpp_nprocs, mpp_procid
# endif
  class(QCMaquis_Solver_t), intent(inout) :: this
  type(AS_Problem_t), intent(in) :: Problem
  character(len=*), intent(in) :: Options(:)
  integer(kind=iwp), intent(out) :: iRc
  integer(kind=iwp) :: i, io, j, nRoots
  logical(kind=iwp) :: Have_M, Have_Sweeps
  character(len=AS_Line_Len) :: Key
  character(len=256) :: WorkDir
  character(len=72) :: ProjectName
  integer(kind=iwp), allocatable :: initial_occ(:,:), iroot(:)
  real(kind=wp), allocatable :: weight(:)
  character(len=AS_Line_Len), allocatable :: Keys(:), Values(:)

  iRc = 0
  this%Has_Run = .false.
  this%Keep_Checkpoints = .false.

  ! The QCMaquis parameters, as (key, value) lines in the order given
  call AS_Option_Pairs(Options,Keys,Values,Keep_Case=.true.)
  dmrg_input%nr_qcmaquis_input_lines = 2*size(Keys)
  ! QCMaquis' own driver reads these lines (key and value alternating, as
  ! master's RGINput block) from dmrg_input%qcmaquis_input (print_dmrg_info).
  ! QCM_Finalize frees them before qcmaquis_interface_deinit, which would
  ! otherwise deallocate them itself
  call mma_deallocate(dmrg_input%qcmaquis_input,safe='*')
  call mma_allocate(dmrg_input%qcmaquis_input,2*size(Keys),Label='qcmaquis_input')
  do i=1,size(Keys)
    dmrg_input%qcmaquis_input(2*i-1) = Keys(i)
    dmrg_input%qcmaquis_input(2*i) = Values(i)
  end do
  Have_Sweeps = .false.
  Have_M = .false.
  do i=1,size(Keys)
    Key = Keys(i)
    call LoCase(Key)
    select case (Key)
      case ('nsweeps')
        read(Values(i),*,iostat=io) qcmaquis_param%num_sweeps
        Have_Sweeps = (io == 0)
      case ('max_bond_dimension')
        read(Values(i),*,iostat=io) qcmaquis_param%M
        Have_M = (io == 0)
      case ('sweep_bond_dimensions')
        Have_M = .true.
      case ('donotdelete')
        this%Keep_Checkpoints = AS_Is_True(Values(i))
    end select
  end do
  if (.not. Have_Sweeps) then
    write(u6,'(1X,A)') 'QCMaquis: the parameter nsweeps is required'
    iRc = 1
  end if
  if (.not. Have_M) then
    write(u6,'(1X,A)') 'QCMaquis: the parameter max_bond_dimension (or sweep_bond_dimensions) is required'
    iRc = 1
  end if
  if (iRc /= 0) then
    call mma_deallocate(Keys)
    call mma_deallocate(Values)
    return
  end if

  ! States in the average and initial occupations
  nRoots = size(Problem%Target_State)
  call mma_deallocate(this%Target_State,safe='*')
  call mma_allocate(this%Target_State,nRoots,Label='QCM_Target')
  this%Target_State(:) = Problem%Target_State(:)
  call mma_allocate(iroot,max(Problem%nStates,nRoots),Label='iroot')
  call mma_allocate(weight,max(Problem%nStates,nRoots),Label='weight')
  iroot(:) = 0
  weight(:) = Zero
  iroot(1:nRoots) = Problem%Target_State(:)
  weight(1:nRoots) = Problem%Weight(:)
  call mma_allocate(initial_occ,Problem%nOrb,nRoots,Label='initial_occ')
  initial_occ(:,:) = 0
  if (allocated(Problem%Guess_Occ)) then
    do j=1,min(nRoots,size(Problem%Guess_Occ,2))
      do i=1,Problem%nOrb
        select case (Problem%Guess_Occ(i,j))
          case ('2')
            initial_occ(i,j) = 4
          case ('u','U')
            initial_occ(i,j) = 3
          case ('d','D')
            initial_occ(i,j) = 2
          case ('0')
            initial_occ(i,j) = 1
        end select
      end do
    end do
  end if

  call get_environment_variable('Project',ProjectName)
  call get_environment_variable('WorkDir',WorkDir)
  ! in QCMaquis spins and irreps start with 0
  call qcmaquis_interface_init(Problem%nElec,Problem%nOrb,Problem%Spin2,Problem%Irrep-1,Problem%nIrrep, &
                               Problem%nOrb_Irrep(1:Problem%nIrrep),qcmaquis_param%conv_thresh,qcmaquis_param%M, &
                               qcmaquis_param%num_sweeps,trim(WorkDir)//'/'//trim(ProjectName),Problem%Need_2RDM,nRoots, &
                               Problem%nStates,iroot,Problem%E_Thr,weight, &
# ifdef _MOLCAS_MPP_
                               nprocs=mpp_nprocs,myrank=mpp_procid, &
# endif
                               initial_occ=initial_occ)
  call mma_deallocate(iroot)
  call mma_deallocate(weight)
  call mma_deallocate(initial_occ)

  ! Pass on the parameters, without comments
  do i=1,size(Keys)
    call remove_comment(Keys(i),'//')
    call remove_comment(Values(i),'//')
    call qcmaquis_interface_set_param(trim(Keys(i)),trim(Values(i)))
  end do
  call mma_deallocate(Keys)
  call mma_deallocate(Values)
  call qcmaquis_interface_stdout(trim(ProjectName)//'.QCMaquis.log')
end subroutine QCM_Setup

subroutine QCM_Solve(this,Problem,Energy,Info)
  use qcmaquis_interface, only: qcmaquis_interface_delete_chkp, qcmaquis_interface_run_dmrg, &
                                qcmaquis_interface_run_starting_guess, qcmaquis_interface_set_param, &
                                qcmaquis_interface_update_integrals
  use qcmaquis_interface_cfg, only: dmrg_energy, dmrg_orbital_space, dmrg_warmup, qcmaquis_param
  use qcmaquis_interface_utility_routines, only: fiedlerorder_length
  class(QCMaquis_Solver_t), intent(inout) :: this
  type(AS_Problem_t), intent(in) :: Problem
  real(kind=wp), intent(out) :: Energy(:)
  type(AS_Info_t), intent(out) :: Info
  integer(kind=iwp) :: ilen, k, nPair
  logical(kind=iwp) :: doEntanglement
  character(len=:), allocatable :: fiedler_order_str

  ! Delete old checkpoints before the first run, unless asked not to
  if ((.not. this%Has_Run) .and. (.not. this%Keep_Checkpoints)) then
    do k=1,size(this%Target_State)
      call qcmaquis_interface_delete_chkp(this%Target_State(k))
    end do
  end if

  call qcmaquis_interface_update_integrals(Problem%h1,Problem%g2,Problem%E_Core)

  ! Fiedler order/CI-DEAS run
  if (dmrg_warmup%dofiedler .or. dmrg_warmup%docideas) then
    ilen = fiedlerorder_length(qcmaquis_param%L)
    call mma_allocate(fiedler_order_str,ilen,Label='fiedler_order_str')
    fiedler_order_str(:) = ' '
    ! if an initial guess is present, use it (required for CI-DEAS)
    if (sum(dmrg_orbital_space%initial_occ) > 0) then
      call qcmaquis_interface_run_starting_guess(size(this%Target_State),dmrg_warmup%dofiedler,dmrg_warmup%docideas, &
                                                 fiedler_order_str, &
                                                 reshape(dmrg_orbital_space%initial_occ,[1,Problem%nOrb*size(this%Target_State)]))
    else
      call qcmaquis_interface_run_starting_guess(size(this%Target_State),dmrg_warmup%dofiedler,dmrg_warmup%docideas, &
                                                 fiedler_order_str)
    end if
    if (dmrg_warmup%dofiedler) call qcmaquis_interface_set_param('orbital_order',fiedler_order_str)
    write(u6,*) 'Fiedler orbital ordering: '//fiedler_order_str
    dmrg_warmup%dofiedler = .false.
    dmrg_warmup%docideas = .false.
    call mma_deallocate(fiedler_order_str)
  end if

  ! The RDMs of all states, the spin density only when asked for
  call Free_RDMs(this)
  nPair = nTri_Elem(Problem%nOrb)
  doEntanglement = Problem%Need_Spin_Density
  call mma_allocate(this%d1all,nPair,Problem%nStates,Label='d1all')
  this%d1all(:,:) = Zero
  if (Problem%Need_2RDM) then
    call mma_allocate(this%d2all,nTri_Elem(nPair),Problem%nStates,Label='d2all')
    this%d2all(:,:) = Zero
  end if
  if (doEntanglement) then
    call mma_allocate(this%spd1all,nPair,Problem%nStates,Label='spd1all')
    this%spd1all(:,:) = Zero
  end if
  if (doEntanglement) then
    if (Problem%Need_2RDM) then
      call qcmaquis_interface_run_dmrg(nstates=Problem%nStates,d1=this%d1all,d2=this%d2all,spd=this%spd1all, &
                                       entanglement=doEntanglement)
    else
      call qcmaquis_interface_run_dmrg(nstates=Problem%nStates,d1=this%d1all,spd=this%spd1all,entanglement=doEntanglement)
    end if
  else
    if (Problem%Need_2RDM) then
      call qcmaquis_interface_run_dmrg(nstates=Problem%nStates,d1=this%d1all,d2=this%d2all,entanglement=doEntanglement)
    else
      call qcmaquis_interface_run_dmrg(nstates=Problem%nStates,d1=this%d1all,entanglement=doEntanglement)
    end if
  end if
  this%Has_Run = .true.

  Energy(1:Problem%nStates) = dmrg_energy%dmrg_state_specific(1:Problem%nStates)
  Info%Have_2RDM = Problem%Need_2RDM
  ! the spin density is only computed at the end, and not used for the spin orbitals
  Info%Have_Spin_Density = .false.
  Info%nMicro = maxval(dmrg_energy%num_sweeps)
  write(Info%Summary,'(A,I3,A,I6,A,ES9.2,A,I3,A)') 'sweeps (root',maxloc(dmrg_energy%num_sweeps,1),'), M', &
                                                   maxval(dmrg_energy%bond_dim),', trunc. weight', &
                                                   maxval(dmrg_energy%max_truncW),' (root',maxloc(dmrg_energy%max_truncW,1),')'
end subroutine QCM_Solve

subroutine QCM_State_RDMs(this,iState,D,DS,P,PA)
  class(QCMaquis_Solver_t), intent(inout) :: this
  integer(kind=iwp), intent(in) :: iState
  real(kind=wp), intent(inout) :: D(:), DS(:), P(:), PA(:)
  integer(kind=iwp) :: n1, n2
  if (.not. allocated(this%d1all)) return
  n1 = size(this%d1all,1)
  D(1:n1) = this%d1all(:,iState)
  if (allocated(this%d2all)) then
    n2 = size(this%d2all,1)
    P(1:n2) = this%d2all(:,iState)
  end if
  ! spin density only when it was computed; no antisymmetric 2-RDM
  if (allocated(this%spd1all)) DS(1:n1) = this%spd1all(:,iState)
  unused_var(PA)
end subroutine QCM_State_RDMs

subroutine Free_RDMs(this)
  class(QCMaquis_Solver_t), intent(inout) :: this
  call mma_deallocate(this%d1all,safe='*')
  call mma_deallocate(this%d2all,safe='*')
  call mma_deallocate(this%spd1all,safe='*')
end subroutine Free_RDMs

function QCM_Label(this) result(Label)
  class(QCMaquis_Solver_t), intent(in) :: this
  character(len=8) :: Label
  Label = 'DMRG'
  unused_var(this)
end function QCM_Label

function QCM_Energy_Tolerance(this) result(Tol)
  class(QCMaquis_Solver_t), intent(in) :: this
  real(kind=wp) :: Tol
  Tol = 1.0e-6_wp
  unused_var(this)
end function QCM_Energy_Tolerance

subroutine QCM_Print_Settings(this,Lu,Problem)
  use qcmaquis_interface_cfg, only: dmrg_orbital_space, dmrg_warmup
  use qcmaquis_interface_utility_routines, only: print_dmrg_info
  class(QCMaquis_Solver_t), intent(in) :: this
  integer(kind=iwp), intent(in) :: Lu
  type(AS_Problem_t), intent(in) :: Problem
  character(len=100) :: dmrg_start_guess
  write(Lu,'(6X,A)') 'QCMaquis DMRG specifications:'
  write(Lu,'(6X,A)') '-----------------------------'
  if (allocated(dmrg_orbital_space%initial_occ)) then
    if (dmrg_orbital_space%initial_occ(1,1) > 0) then
      dmrg_start_guess = 'Single determinant'
    else if (dmrg_warmup%doCIDEAS) then
      dmrg_start_guess = 'CI-DEAS'
    else
      dmrg_start_guess = 'Random numbers (default)'
    end if
  else
    dmrg_start_guess = 'Random numbers (default)'
  end if
  call print_dmrg_info(Lu,'(6X,    ',1,dmrg_start_guess,size(Problem%Target_State),Problem%E_Thr)
  write(Lu,*)
  unused_var(this)
end subroutine QCM_Print_Settings

!> The reference is the MPS of the RF root, copied to rf.*_state.h5
function QCM_Has_Reference(this) result(Has)
  class(QCMaquis_Solver_t), intent(inout) :: this
  logical(kind=iwp) :: Has
  call f_inquire('rf.results_state.h5',Has)
  unused_var(this)
end function QCM_Has_Reference

function QCM_Reference_Overlap(this,iState) result(q)
  use qcmaquis_interface, only: qcmaquis_interface_get_overlap
  class(QCMaquis_Solver_t), intent(inout) :: this
  integer(kind=iwp), intent(in) :: iState
  real(kind=wp) :: q
  q = abs(qcmaquis_interface_get_overlap(iState))
  unused_var(this)
end function QCM_Reference_Overlap

subroutine QCM_Store_Reference(this,iState)
  use qcmaquis_interface_utility_routines, only: file_name_generator
  class(QCMaquis_Solver_t), intent(inout) :: this
  integer(kind=iwp), intent(in) :: iState
  integer(kind=iwp) :: iErr
  character(len=2300) :: maquis_name_results, maquis_name_states
  maquis_name_states = ''
  maquis_name_results = ''
  call file_name_generator(iState-1,'checkpoint_state.','.h5',maquis_name_states)
  call file_name_generator(iState-1,'results_state.','.h5',maquis_name_results)
  call systemf('cp -f '//trim(maquis_name_results)//' rf.results_state.h5',iErr)
  if (iErr == 0) call systemf('rm -rf rf.checkpoint_state.h5',iErr)
  if (iErr == 0) call systemf('cp -r '//trim(maquis_name_states)//' rf.checkpoint_state.h5',iErr)
  unused_var(this)
end subroutine QCM_Store_Reference

function QCM_Yes(this) result(Res)
  class(QCMaquis_Solver_t), intent(in) :: this
  logical(kind=iwp) :: Res
  Res = .true.
  unused_var(this)
end function QCM_Yes

!> The MPS checkpoint of state iState
function QCM_State_File(this,iState) result(Name)
  use qcmaquis_interface_cfg, only: dmrg_file
  class(QCMaquis_Solver_t), intent(in) :: this
  integer(kind=iwp), intent(in) :: iState
  character(len=256) :: Name
  Name = ''
  if (allocated(dmrg_file%qcmaquis_checkpoint_file)) then
    if (iState <= size(dmrg_file%qcmaquis_checkpoint_file)) Name = dmrg_file%qcmaquis_checkpoint_file(iState)
  end if
  unused_var(this)
end function QCM_State_File

!> Templates for the 4-RDM and 3-TDM evaluation of (CD)-DMRG-NEVPT2, which
!> the NEVPT2 module then runs; and close the interface.
subroutine QCM_Finalize(this,Problem)
  use qcmaquis_interface, only: qcmaquis_interface_deinit, qcmaquis_interface_prepare_hirdm_template, TEMPLATE_4RDM, &
                                TEMPLATE_TRANSITION_3RDM
  use qcmaquis_interface_cfg, only: dmrg_input, qcmaquis_param
  use qcmaquis_interface_mpssi, only: qcmaquis_mpssi_transform
  use fortran_strings, only: str
  class(QCMaquis_Solver_t), intent(inout) :: this
  type(AS_Problem_t), intent(in) :: Problem
  integer(kind=iwp) :: i, j, nRoots

  if (Problem%Prepare_PT2) then
    nRoots = size(Problem%Target_State)
    if (Problem%nElec > 3) then ! Ignore 4-RDM if we have <4 electrons
      do i=1,nRoots
        write(u6,'(a)') 'Writing 4-RDM QCMaquis template for state '//str(i)
        call qcmaquis_interface_prepare_hirdm_template(filename='meas-4rdm.'//str(i-1)//'.in',state=i-1,tpl=TEMPLATE_4RDM)
        call qcmaquis_mpssi_transform(trim(qcmaquis_param%workdir)//'/'//trim(qcmaquis_param%project_name),i)
      end do
    else
      write(u6,*) 'Skipping 4-RDM QCMaquis template generation since we have less than 4 electrons.'
    end if
    if (Problem%nElec > 2) then ! 3-TDM templates, but only with more than 2 electrons
      do i=1,nRoots
        do j=i+1,nRoots
          write(u6,'(a)') 'Writing 3-TDM QCMaquis template for states '//str(i)//' and '//str(j)
          call qcmaquis_interface_prepare_hirdm_template(filename='meas-3tdm.'//str(i-1)//'.'//str(j-1)//'.in',state=i-1, &
                                                         state_j=j-1,tpl=TEMPLATE_TRANSITION_3RDM)
        end do
      end do
    else
      write(u6,*) 'Skipping 3-RDM QCMaquis template generation since we have less than 3 electrons.'
    end if
  end if
  call Free_RDMs(this)
  call mma_deallocate(this%Target_State,safe='*')
  ! allocated by QCM_Setup with the memory manager (see there)
  call mma_deallocate(dmrg_input%qcmaquis_input,safe='*')
  call qcmaquis_interface_deinit()
end subroutine QCM_Finalize

end module QCMaquis_Solver
