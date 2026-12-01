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
!  CheMPS2_Solver
!
!> @brief
!>   The CheMPS2 DMRG code (S. Wouters) behind the AS_Solver interface.
!>
!> @details
!> CheMPS2 runs as the executable chemps2 and exchanges files with
!> OpenMolcas. Options (RGINput / DMRGSettings, "key = value"):
!>   max_bond_dimension  number of renormalized states m (required)
!>   max_sweeps          maximum number of sweeps (8)
!>   max_sweeps_rdm      maximum number of sweeps for the n-RDMs (5*max_sweeps)
!>   restart_threshold   orbital gradient below which DMRG restarts (0.005)
!>   davidson_tol        minimum Davidson tolerance (1e-7)
!>   noise               noise prefactor (0.05)
!>   restart             true: restart from checkpoint files of an earlier run
!>   restart_scheme      0, 1 or 2: checkpoint files for the n-RDMs (0)
!>   3rdm                true: 3-RDM and Fock-contracted 4-RDM at the end
!>   no4rdm              true: no Fock-contracted 4-RDM
!>   noncanonical        true: keep noncanonical active orbitals
!> The initial occupations come from HFOCcupation/SOCC of the MCSCF input.
!***********************************************************************

#include "macros.fh"

module CheMPS2_Solver

use AS_Solver, only: AS_Get_Option, AS_Info_t, AS_Is_True, AS_Line_Len, AS_Problem_t, AS_Solver_t, AS_Unknown_Options
use CheMPS2_Data, only: CBLBM, chemps2_blb, chemps2_can, chemps2_lrestart, chemps2_no4rdm, chemps2_noise, chemps2_restart, &
                        davidson_tol, Do3RDM, hfocc, iCIonly, iOrbTyp, ISPIN, ITER, lroots, max_canonical, max_sweep, MxDMRG, NAC, &
                        NACPAR, NACPR2, NACTEL, NASH, NSYM, STSYM, THRE
use Index_Functions, only: nTri_Elem
use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Zero, Half
use Definitions, only: wp, iwp, u6

implicit none
private

type, extends(AS_Solver_t) :: CheMPS2_Solver_t
  logical(kind=iwp) :: Has_Run = .false.
contains
  procedure :: setup => CheMPS2_Setup
  procedure :: solve => CheMPS2_Solve
  procedure :: state_rdms => CheMPS2_State_RDMs
  procedure :: label => CheMPS2_Label
  procedure :: print_settings => CheMPS2_Print_Settings
  procedure :: output_orbitals => CheMPS2_Output_Orbitals
  procedure :: finalize => CheMPS2_Finalize
end type CheMPS2_Solver_t

character(len=18), parameter :: Known(11) = ['max_bond_dimension','max_sweeps        ','max_sweeps_rdm    ', &
                                             'restart_threshold ','davidson_tol      ','noise             ', &
                                             'restart           ','restart_scheme    ','3rdm              ', &
                                             'no4rdm            ','noncanonical      ']

public :: CheMPS2_Solver_t

contains

subroutine CheMPS2_Setup(this,Problem,Options,iRc)
  class(CheMPS2_Solver_t), intent(inout) :: this
  type(AS_Problem_t), intent(in) :: Problem
  character(len=*), intent(in) :: Options(:)
  integer(kind=iwp), intent(out) :: iRc
  integer(kind=iwp) :: i
  logical(kind=iwp) :: Have_Sweeps_RDM

  iRc = 0
  this%Has_Run = .false.
  NSYM = Problem%nIrrep
  NASH(:) = Problem%nOrb_Irrep(:)
  NAC = Problem%nOrb
  NACPAR = nTri_Elem(NAC)
  NACPR2 = nTri_Elem(NACPAR)
  NACTEL = Problem%nElec
  ISPIN = Problem%Spin2+1
  STSYM = Problem%Irrep
  lroots = Problem%nStates
  THRE = Problem%E_Thr

  if (AS_Unknown_Options(Options,Known,'CheMPS2') > 0) iRc = 1
  MxDMRG = 0
  call Int_Option('max_bond_dimension',MxDMRG)
  if (MxDMRG <= 0) then
    write(u6,'(1X,A)') 'CheMPS2: the option max_bond_dimension (a positive integer) is required'
    iRc = 1
  end if
  max_sweep = 8
  call Int_Option('max_sweeps',max_sweep)
  max_canonical = -1
  call Int_Option('max_sweeps_rdm',max_canonical)
  Have_Sweeps_RDM = (max_canonical > 0)
  if (.not. Have_Sweeps_RDM) max_canonical = 5*max_sweep
  chemps2_blb = 0.5e-2_wp
  call Real_Option('restart_threshold',chemps2_blb)
  davidson_tol = 1.0e-7_wp
  call Real_Option('davidson_tol',davidson_tol)
  chemps2_noise = 0.05_wp
  call Real_Option('noise',chemps2_noise)
  chemps2_restart = Logical_Option('restart')
  chemps2_lrestart = 0
  call Int_Option('restart_scheme',chemps2_lrestart)
  Do3RDM = Logical_Option('3rdm')
  chemps2_no4rdm = Logical_Option('no4rdm')
  chemps2_can = .not. Logical_Option('noncanonical')

  call mma_deallocate(hfocc,safe='*')
  call mma_allocate(hfocc,max(NAC,1),Label='hfocc')
  hfocc(:) = 0
  if (allocated(Problem%Guess_Occ)) then
    do i=1,NAC
      select case (Problem%Guess_Occ(i,1))
        case ('2')
          hfocc(i) = 2
        case ('1','u','U','d','D')
          hfocc(i) = 1
      end select
    end do
  end if

  contains

  subroutine Int_Option(Key,Val)
    character(len=*), intent(in) :: Key
    integer(kind=iwp), intent(inout) :: Val
    integer(kind=iwp) :: io
    logical(kind=iwp) :: Found
    character(len=AS_Line_Len) :: Text
    call AS_Get_Option(Options,Key,Text,Found)
    if (.not. Found) return
    read(Text,*,iostat=io) Val
    if (io /= 0) then
      write(u6,'(1X,A)') 'CheMPS2: an integer is expected for '//Key
      iRc = 1
    end if
  end subroutine Int_Option

  subroutine Real_Option(Key,Val)
    character(len=*), intent(in) :: Key
    real(kind=wp), intent(inout) :: Val
    integer(kind=iwp) :: io
    logical(kind=iwp) :: Found
    character(len=AS_Line_Len) :: Text
    call AS_Get_Option(Options,Key,Text,Found)
    if (.not. Found) return
    read(Text,*,iostat=io) Val
    if (io /= 0) then
      write(u6,'(1X,A)') 'CheMPS2: a number is expected for '//Key
      iRc = 1
    end if
  end subroutine Real_Option

  function Logical_Option(Key) result(Val)
    character(len=*), intent(in) :: Key
    logical(kind=iwp) :: Val
    logical(kind=iwp) :: Found
    character(len=AS_Line_Len) :: Text
    call AS_Get_Option(Options,Key,Text,Found)
    Val = Found .and. AS_Is_True(Text)
  end function Logical_Option

end subroutine CheMPS2_Setup

subroutine CheMPS2_Solve(this,Problem,Energy,Info)
  use CheMPS2_Interface, only: Chemps2Ctl
  class(CheMPS2_Solver_t), intent(inout) :: this
  type(AS_Problem_t), intent(in) :: Problem
  real(kind=wp), intent(out) :: Energy(:)
  type(AS_Info_t), intent(out) :: Info

  ITER = Problem%Iteration
  iCIonly = merge(1,0,Problem%CI_Only)
  iOrbTyp = merge(2,0,Problem%Canonical)
  CBLBM = Problem%Max_Gradient
  call CheMPS2_Energy_Alloc()
  ! The Fock matrix for the F.4-RDM of the final run
  if ((Problem%Stage == 2) .and. Do3RDM .and. allocated(Problem%Fock)) call Write_Fock(Problem)
  call Chemps2Ctl(Problem%h1,Problem%g2,Problem%Stage,merge(1,0,this%Has_Run))
  this%Has_Run = .true.
  call CheMPS2_Energy_Get(Energy)
  Info%nMicro = 0
  Info%Summary = ''
end subroutine CheMPS2_Solve

!> FOCK_CHEMPS2: active-space Fock matrix, orbitals in MOLPRO irrep labels
subroutine Write_Fock(Problem)
  type(AS_Problem_t), intent(in) :: Problem
  integer(kind=iwp) :: iChMolpro(8), iOrb, iSym, j, jOrb, Lu
  character(len=3) :: Label
  integer(kind=iwp), external :: IsFreeUnit

  call MOLPRO_ChTab(NSYM,Label,iChMolpro)
  Lu = IsFreeUnit(27)
  call molcas_open(Lu,'FOCK_CHEMPS2')
  write(Lu,'(1X,A12,I2,A1)') '&FOCK NACT= ',NAC,','
  write(Lu,'(2X,A7)',advance='no') 'ORBSYM='
  do iSym=1,NSYM
    do j=1,NASH(iSym)
      write(Lu,'(I1,A1)',advance='no') iChMolpro(iSym),','
    end do
  end do
  write(Lu,*)
  write(Lu,*) '/'
  do iOrb=1,NAC
    do jOrb=1,iOrb
      if (Problem%Canonical .and. (jOrb /= iOrb)) cycle
      if ((jOrb /= iOrb) .and. (Problem%Fock(iOrb,jOrb) == Zero)) cycle
      write(Lu,'(1X,ES23.16E2,I4,I4)') Problem%Fock(iOrb,jOrb),iOrb,jOrb
      if (iOrb /= jOrb) write(Lu,'(1X,ES23.16E2,I4,I4)') Problem%Fock(iOrb,jOrb),jOrb,iOrb
    end do
  end do
  close(Lu)
end subroutine Write_Fock

subroutine CheMPS2_State_RDMs(this,iState,D,DS,P,PA)
  use CheMPS2_Interface, only: CHEMPS2_DENSI_RASSCF
  class(CheMPS2_Solver_t), intent(inout) :: this
  integer(kind=iwp), intent(in) :: iState
  real(kind=wp), intent(inout) :: D(:), DS(:), P(:), PA(:)
  real(kind=wp), allocatable :: Pscr(:)
  if ((NAC < 1) .or. (NACTEL < 1)) return
  call mma_allocate(Pscr,NAC**4,Label='Pscr')
  call chemps2_densi_rasscf(iState,D,DS,P,PA,Pscr)
  call mma_deallocate(Pscr)
  unused_var(this)
end subroutine CheMPS2_State_RDMs

function CheMPS2_Label(this) result(Label)
  class(CheMPS2_Solver_t), intent(in) :: this
  character(len=8) :: Label
  Label = 'DMRG'
  unused_var(this)
end function CheMPS2_Label

!> The 3-RDM/F.4-RDM need pseudo-canonical orbitals, unless the
!> noncanonical option keeps the active orbitals as they are
function CheMPS2_Output_Orbitals(this) result(Typ)
  class(CheMPS2_Solver_t), intent(in) :: this
  integer(kind=iwp) :: Typ
  Typ = 0
  if (.not. chemps2_can) then
    Typ = 1
  else if (Do3RDM) then
    Typ = 2
  end if
  unused_var(this)
end function CheMPS2_Output_Orbitals

subroutine CheMPS2_Print_Settings(this,Lu,Problem)
  class(CheMPS2_Solver_t), intent(in) :: this
  integer(kind=iwp), intent(in) :: Lu
  type(AS_Problem_t), intent(in) :: Problem
  character(len=3) :: SNAC
  write(Lu,'(6X,A)') 'CheMPS2 DMRG specifications:'
  write(Lu,'(6X,A)') '----------------------------'
  write(Lu,'(6X,A,T45,I6)') 'Number of renormalized basis',MxDMRG
  write(Lu,'(6X,A,T45,I6)') 'Number of root(s) required',Problem%nStates
  write(Lu,'(6X,A,T45,I6)') 'Maximum number of sweeps',max_sweep
  write(Lu,'(6X,A,T45,I6)') 'Maximum number of sweeps in RDM',max_canonical
  write(Lu,'(6X,A,T45,ES10.3)') 'Threshold for restarting',chemps2_blb
  write(Lu,'(6X,A,T45,ES10.3)') 'Minimum Davidson tolerance',davidson_tol
  write(Lu,'(6X,A,T45,ES10.3)') 'DMRG convergence threshold',Half*THRE
  write(Lu,'(6X,A,T45,ES10.3)') 'Noise prefactor',chemps2_noise
  write(Lu,'(6X,A,T45,L6)') 'Restart from previous calculation',chemps2_restart
  write(Lu,'(6X,A,T45,L6)') 'Calculate 3-RDM and F.4-RDM',Do3RDM
  write(Lu,'(6X,A,T45,L6)') 'Disable F.4-RDM',chemps2_no4rdm
  write(Lu,'(6X,A,T45,I6)') 'Restart scheme in 3-RDM and F.4-RDM',chemps2_lrestart
  write(SNAC,'(I3)') max(NAC,1)
  write(Lu,'(6X,A,T45,'//trim(adjustl(SNAC))//'I2)') 'Occupation guess',hfocc(1:NAC)
  write(Lu,*)
  unused_var(this)
end subroutine CheMPS2_Print_Settings

!> Free the module arrays of CheMPS2_Data
subroutine CheMPS2_Finalize(this,Problem)
  class(CheMPS2_Solver_t), intent(inout) :: this
  type(AS_Problem_t), intent(in) :: Problem
  call mma_deallocate(hfocc,safe='*')
  call CheMPS2_Energy_Free()
  unused_var(this)
  unused_var(Problem)
end subroutine CheMPS2_Finalize

!> (Re)allocate the root energies of CheMPS2_Data (zero)
subroutine CheMPS2_Energy_Alloc()
  use CheMPS2_Data, only: Energy
  call mma_deallocate(Energy,safe='*')
  call mma_allocate(Energy,lroots,Label='CheMPS2_Energy')
  Energy(:) = Zero
end subroutine CheMPS2_Energy_Alloc

!> The root energies of the last Chemps2Ctl call
subroutine CheMPS2_Energy_Get(E)
  use CheMPS2_Data, only: Energy
  real(kind=wp), intent(inout) :: E(:)
  E(1:lroots) = Energy(1:lroots)
end subroutine CheMPS2_Energy_Get

!> Free the root energies of CheMPS2_Data
subroutine CheMPS2_Energy_Free()
  use CheMPS2_Data, only: Energy
  call mma_deallocate(Energy,safe='*')
end subroutine CheMPS2_Energy_Free

end module CheMPS2_Solver
