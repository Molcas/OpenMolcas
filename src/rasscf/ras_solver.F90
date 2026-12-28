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
!  RAS_Solver
!
!> @brief
!>   The active-space solver of a RASSCF calculation, seen from RASSCF.
!>
!> @details
!> RASSCF talks to its CI/DMRG/SHCI solver only through the AS_Solver
!> interface (as_solver_util). This module holds the solver object and
!> the problem description, creates the solver from its name (the only
!> place that knows the names), and answers RASSCF's questions about it.
!>
!> NECI and CC-CI are not AS_Solver_t solvers (they run through
!> CI_solver_t directly); for them the queries give the answers RASSCF
!> has always assumed.
!***********************************************************************

module RAS_Solver

use AS_Solver, only: AS_Info_t, AS_Input_Free, AS_Input_Lines, AS_Input_Name, AS_Problem_t, AS_Solver_t
use rasscf_global, only: iRoot, l_casdft, lRoots, NAC, nRoots, ThrE, Weight
use Orbital_Spaces, only: NASH, NBAS, NFRO, NISH, NORB, NSYM
use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Zero
use Definitions, only: wp, iwp, u6

implicit none
private

!> The part of the problem that is fixed during the calculation
type(AS_Problem_t) :: Problem
!> From the last solve
type(AS_Info_t) :: Last_Info
!> NEVPt2prep: prepare for multireference perturbation theory
logical(kind=iwp) :: Prepare_PT2 = .false.
!> Active Fock matrix in the current orbitals, when known (see Save_Active_Fock)
real(kind=wp), allocatable :: Active_Fock(:,:)
!> Initial occupations given in the input (SOCC, HFOCcupation)
character, allocatable :: Guess_Occ(:,:)
!> The solver (Create_Solver)
class(AS_Solver_t), allocatable :: Solver

public :: Active_Fock, Create_Solver, Guess_Occ, Last_Info, Prepare_PT2, Problem, Read_Guess_Occ, Set_Active_Fock_Diagonal, &
          Set_Active_Fock_FA, Solver, Solver_Allows_Orbital_Change, Solver_CI_HDiag, Solver_CI_Length, Solver_CI_No_Access, &
          Solver_CI_Sigma, Solver_CI_Transition_RDMs, Solver_Deterministic_RDMs, Solver_Energy_Tolerance, Solver_Finalize, &
          Solver_Get_CI, Solver_Has_CI_Vectors, Solver_Has_State_Files, Solver_Label, Solver_Output_Orbitals, &
          Solver_Print_Settings, Solver_Put_CI, Solver_Restore_State, Solver_Save_State, Solver_Setup, Solver_Solve, &
          Solver_State_File, Solver_State_RDMs

contains

!> Create the solver named Name (lower case; blank: the CI of RASSCF)
subroutine Create_Solver(Name,iRc)
  use DMRG_Backends, only: Block_Available, CheMPS2_Available, Dice_Available, QCMaquis_Available
  use Native_CI_Solver, only: Native_CI_solver_t
  use QCMaquis_Solver, only: QCMaquis_Solver_t
  use Block_Solver, only: Block_Solver_t
  use CheMPS2_Solver, only: CheMPS2_Solver_t
  use Dice_Solver, only: Dice_Solver_t
  character(len=*), intent(in) :: Name
  integer(kind=iwp), intent(out) :: iRc

  iRc = 0
  if (allocated(Solver)) deallocate(Solver)
  select case (Name)
    case ('','ci')
      allocate(Native_CI_solver_t :: Solver)
    case ('qcmaquis')
      if (QCMaquis_Available) allocate(QCMaquis_Solver_t :: Solver)
      call Check('QCMaquis','DMRG')
    case ('block')
      if (Block_Available) allocate(Block_Solver_t :: Solver)
      call Check('Block','BLOCK')
    case ('chemps2')
      if (CheMPS2_Available) allocate(CheMPS2_Solver_t :: Solver)
      call Check('CheMPS2','CHEMPS2')
    case ('dice')
      if (Dice_Available) allocate(Dice_Solver_t :: Solver)
      call Check('Dice','DICE')
    case default
      call WarningMessage(2,'Error in input processing.')
      write(u6,'(1X,A)') 'Unknown CI solver "'//trim(Name)//'"; use CI, QCMaquis, Block, CheMPS2, Dice, NECI or CC'
      iRc = 1
  end select

  contains

  subroutine Check(Code,Option)
    character(len=*), intent(in) :: Code, Option
    if (allocated(Solver)) return
    call WarningMessage(2,'Error in input processing.')
    write(u6,'(1X,A)') Code//' requested, but OpenMolcas was configured without it ('//Option//'=OFF).'
    iRc = 1
  end subroutine Check

end subroutine Create_Solver

!> Fill the fixed part of the problem from the RASSCF input and set up
!> the solver with its input lines
subroutine Solver_Setup(iRc)
  use CI_Input, only: ISPIN, NACTEL, STSYM
  use input_ras, only: Key
  integer(kind=iwp), intent(out) :: iRc
  character :: No_Lines(0)

  iRc = 0
  if (.not. allocated(Solver)) return
  Problem%nIrrep = NSYM
  Problem%nOrb_Irrep(:) = 0
  Problem%nOrb_Irrep(1:NSYM) = NASH(1:NSYM)
  Problem%nOrb = NAC
  Problem%nElec = NACTEL
  Problem%Spin2 = ISPIN-1
  Problem%Irrep = STSYM
  Problem%nStates = lRoots
  call mma_deallocate(Problem%Target_State,safe='*')
  call mma_deallocate(Problem%Weight,safe='*')
  call mma_allocate(Problem%Target_State,nRoots,Label='AS_Target')
  call mma_allocate(Problem%Weight,nRoots,Label='AS_Weight')
  Problem%Target_State(:) = iRoot(1:nRoots)
  Problem%Weight(:) = Weight(1:nRoots)
  call mma_deallocate(Problem%Guess_Occ,safe='*')
  if (allocated(Guess_Occ)) then
    call mma_allocate(Problem%Guess_Occ,size(Guess_Occ,1,kind=iwp),size(Guess_Occ,2,kind=iwp),Label='AS_Guess_Occ')
    Problem%Guess_Occ(:,:) = Guess_Occ(:,:)
  end if
  Problem%E_Thr = ThrE
  Problem%CI_Only = Key('CION')
  Problem%Need_2RDM = l_casdft .or. (.not. Key('CION'))
  Problem%Prepare_PT2 = Prepare_PT2

  if (allocated(AS_Input_Lines)) then
    call Solver%setup(Problem,AS_Input_Lines,iRc)
  else
    call Solver%setup(Problem,No_Lines,iRc)
  end if
  if (iRc /= 0) call WarningMessage(2,'Error in the input of the CI solver ('//trim(AS_Input_Name)//').')
end subroutine Solver_Setup

!> Output orbitals the solver needs (OUTOrbitals type: 0 no preference,
!> 1 average, 2 pseudo-canonical), e.g. for the RDMs of a later CASPT2
function Solver_Output_Orbitals() result(Typ)
  integer(kind=iwp) :: Typ
  Typ = 0
  if (allocated(Solver)) Typ = Solver%output_orbitals()
end function Solver_Output_Orbitals

!> The states are CI vectors of RASSCF itself (on JOBIPH)
function Solver_Has_CI_Vectors() result(Res)
  logical(kind=iwp) :: Res
  Res = .false.
  if (allocated(Solver)) Res = Solver%has_ci_vectors()
end function Solver_Has_CI_Vectors

!> RASSCF may change the active orbitals (to natural orbitals) between
!> iterations: the wave function follows (or is recomputed from scratch,
!> as by NECI and CC-CI)
function Solver_Allows_Orbital_Change() result(Res)
  logical(kind=iwp) :: Res
  Res = .true.
  if (allocated(Solver)) Res = Solver%follows_orbital_rotation()
end function Solver_Allows_Orbital_Change

!> The state densities are deterministic, without sampling noise (for a
!> truncated wave function, DMRG or SHCI, those of that wave function): every
!> AS_Solver_t solver; .false. for NECI (FCIQMC, sampled RDMs) and CC-CI,
!> which are not AS_Solver_t solvers (proc_inp does not create one for them)
function Solver_Deterministic_RDMs() result(Res)
  logical(kind=iwp) :: Res
  Res = allocated(Solver)
end function Solver_Deterministic_RDMs

function Solver_Label() result(Label)
  character(len=8) :: Label
  Label = 'CI'
  if (allocated(Solver)) Label = Solver%label()
end function Solver_Label

function Solver_Energy_Tolerance() result(Tol)
  real(kind=wp) :: Tol
  Tol = 1.0e-10_wp
  if (allocated(Solver)) Tol = Solver%energy_tolerance()
end function Solver_Energy_Tolerance

subroutine Solver_Print_Settings(Lu)
  integer(kind=iwp), intent(in) :: Lu
  if (allocated(Solver)) call Solver%print_settings(Lu,Problem)
end subroutine Solver_Print_Settings

!> One solve of Problem: Energy(lRoots) of the roots, Info how it went.
!> A module procedure on purpose, for callers that are internal procedures
!> (WMK_Second_Order CI_Step): ifort 13 mishandles type-bound calls on
!> polymorphic module variables inside internal procedures (internal
!> compiler error in RASSCF; heap corruption suspected in CI_Step)
subroutine Solver_Solve(Energy,Info)
  real(kind=wp), intent(out) :: Energy(:)
  type(AS_Info_t), intent(out) :: Info
  call Solver%solve(Problem,Energy,Info)
end subroutine Solver_Solve

!> Density matrices of state iState of the current solution
subroutine Solver_State_RDMs(iState,D,DS,P,PA)
  integer(kind=iwp), intent(in) :: iState
  real(kind=wp), intent(inout) :: D(:), DS(:), P(:), PA(:)
  D(:) = Zero
  DS(:) = Zero
  P(:) = Zero
  PA(:) = Zero
  if (allocated(Solver)) call Solver%state_rdms(iState,D,DS,P,PA)
end subroutine Solver_State_RDMs

!> Each state is kept in a file (e.g. an MPS checkpoint) for later programs
function Solver_Has_State_Files() result(Res)
  logical(kind=iwp) :: Res
  Res = .false.
  if (allocated(Solver)) Res = Solver%has_state_files()
end function Solver_Has_State_Files

!> File holding state iState (e.g. an MPS checkpoint), blank if none
function Solver_State_File(iState) result(Name)
  integer(kind=iwp), intent(in) :: iState
  character(len=256) :: Name
  Name = ''
  if (allocated(Solver)) Name = Solver%state_file(iState)
end function Solver_State_File

!> Keep a copy of the solver state (CI vectors); .false. if the solver cannot
function Solver_Save_State() result(Done)
  logical(kind=iwp) :: Done
  Done = .false.
  if (allocated(Solver)) Done = Solver%save_state()
end function Solver_Save_State

!> Back to the saved solver state; .false. if the solver cannot (or nothing saved)
function Solver_Restore_State() result(Done)
  logical(kind=iwp) :: Done
  Done = .false.
  if (allocated(Solver)) Done = Solver%restore_state()
end function Solver_Restore_State

!> CI operations of the solver (AS_Solver: ci_length ...; see there for the
!> layouts): length of one CI vector (0: no access), get/put the vector of a
!> state, s = H c with the operator (h1, g2), its diagonal, transition densities
function Solver_CI_Length() result(n)
  integer(kind=iwp) :: n
  n = 0
  if (allocated(Solver)) n = Solver%ci_length()
end function Solver_CI_Length

function Solver_CI_No_Access() result(Why)
  character(len=80) :: Why
  Why = 'no active-space solver'
  if (allocated(Solver)) Why = Solver%ci_no_access()
end function Solver_CI_No_Access

function Solver_Get_CI(iState,c) result(Done)
  integer(kind=iwp), intent(in) :: iState
  real(kind=wp), intent(out) :: c(:)
  logical(kind=iwp) :: Done
  Done = .false.
  c(:) = Zero
  if (allocated(Solver)) Done = Solver%get_ci_vector(iState,c)
end function Solver_Get_CI

function Solver_Put_CI(iState,c) result(Done)
  integer(kind=iwp), intent(in) :: iState
  real(kind=wp), intent(in) :: c(:)
  logical(kind=iwp) :: Done
  Done = .false.
  if (allocated(Solver)) Done = Solver%put_ci_vector(iState,c)
end function Solver_Put_CI

function Solver_CI_Sigma(h1,g2,c,s) result(Done)
  real(kind=wp), intent(in) :: h1(:), g2(:), c(:)
  real(kind=wp), intent(out) :: s(:)
  logical(kind=iwp) :: Done
  Done = .false.
  s(:) = Zero
  if (allocated(Solver)) Done = Solver%ci_sigma(h1,g2,c,s)
end function Solver_CI_Sigma

function Solver_CI_HDiag(h1,g2,d) result(Done)
  real(kind=wp), intent(in) :: h1(:), g2(:)
  real(kind=wp), intent(out) :: d(:)
  logical(kind=iwp) :: Done
  Done = .false.
  d(:) = Zero
  if (allocated(Solver)) Done = Solver%ci_hdiag(h1,g2,d)
end function Solver_CI_HDiag

function Solver_CI_Transition_RDMs(L,R,D,P) result(Done)
  real(kind=wp), intent(in) :: L(:), R(:)
  real(kind=wp), intent(out) :: D(:), P(:)
  logical(kind=iwp) :: Done
  Done = .false.
  D(:) = Zero
  P(:) = Zero
  if (allocated(Solver)) Done = Solver%ci_transition_rdms(L,R,D,P)
end function Solver_CI_Transition_RDMs

subroutine Solver_Finalize()
  if (allocated(Solver)) then
    call Solver%finalize(Problem)
    deallocate(Solver)
  end if
  ! the data of this run: the solver input (RGINput, DMRG; read again by
  ! the next RASSCF run), the occupation guess, the problem arrays
  call mma_deallocate(Active_Fock,safe='*')
  call mma_deallocate(Guess_Occ,safe='*')
  call mma_deallocate(Problem%Target_State,safe='*')
  call mma_deallocate(Problem%Weight,safe='*')
  call mma_deallocate(Problem%Guess_Occ,safe='*')
  call mma_deallocate(Problem%h1,safe='*')
  call mma_deallocate(Problem%g2,safe='*')
  call mma_deallocate(Problem%Fock,safe='*')
  call AS_Input_Free()
end subroutine Solver_Finalize

!> Active Fock matrix from FA (triangular per irrep, in the current MOs),
!> for solvers that prepare perturbation theory (Problem%Fock)
subroutine Set_Active_Fock_FA(FA)
  use Index_Functions, only: nTri_Elem
  real(kind=wp), intent(in) :: FA(*)
  integer(kind=iwp) :: iAct, iActOffset, iOff, iSym, jAct
  call mma_deallocate(Active_Fock,safe='*')
  call mma_allocate(Active_Fock,NAC,NAC,Label='Active_Fock')
  Active_Fock(:,:) = Zero
  iOff = 1
  iActOffset = 0
  do iSym=1,NSYM
    do iAct=1,NASH(iSym)
      do jAct=1,iAct
        Active_Fock(iAct+iActOffset,jAct+iActOffset) = FA((iOff-1)+nTri_Elem(NISH(iSym)+iAct)-(iAct-jAct))
        Active_Fock(jAct+iActOffset,iAct+iActOffset) = Active_Fock(iAct+iActOffset,jAct+iActOffset)
      end do
    end do
    iOff = iOff+nTri_Elem(NORB(iSym))
    iActOffset = iActOffset+NASH(iSym)
  end do
end subroutine Set_Active_Fock_FA

!> Active Fock matrix of pseudo-canonical orbitals: diagonal, from FDIAG
subroutine Set_Active_Fock_Diagonal(FDIAG)
  real(kind=wp), intent(in) :: FDIAG(*)
  integer(kind=iwp) :: iAct, iActOffset, iB, iSym
  call mma_deallocate(Active_Fock,safe='*')
  call mma_allocate(Active_Fock,NAC,NAC,Label='Active_Fock')
  Active_Fock(:,:) = Zero
  iB = 0
  iActOffset = 0
  do iSym=1,NSYM
    do iAct=1,NASH(iSym)
      Active_Fock(iAct+iActOffset,iAct+iActOffset) = FDIAG(iB+NFRO(iSym)+NISH(iSym)+iAct)
    end do
    iB = iB+NBAS(iSym)
    iActOffset = iActOffset+NASH(iSym)
  end do
end subroutine Set_Active_Fock_Diagonal

!> @brief
!>   Read initial occupations of the active orbitals (SOCC keyword).
!>
!> @details
!> One line for each column of Occ (state); on each line one character
!> per active orbital, 2, u, d or 0, separated by blanks or commas
!> (or not at all).
!>
!> @param[in]  Lu   Input unit, positioned after the keyword
!> @param[out] Occ  Occupations (orbitals, states)
!> @param[out] iRc  0 on success
subroutine Read_Guess_Occ(Lu,Occ,iRc)

  integer(kind=iwp), intent(in) :: Lu
  character, intent(out) :: Occ(:,:)
  integer(kind=iwp), intent(out) :: iRc
  integer(kind=iwp) :: i, io, j, k
  character(len=800) :: Line
  character :: c

  iRc = 0
  Occ(:,:) = '0'
  do i=1,size(Occ,2,kind=iwp)
    read(Lu,'(A)',iostat=io) Line
    if (io /= 0) then
      iRc = 1
      return
    end if
    j = 0
    do k=1,len_trim(Line,kind=iwp)
      c = Line(k:k)
      if ((c == ' ') .or. (c == ',')) cycle
      j = j+1
      if (j > size(Occ,1,kind=iwp)) exit
      select case (c)
        case ('2','0')
          Occ(j,i) = c
        case ('u','U')
          Occ(j,i) = 'u'
        case ('d','D')
          Occ(j,i) = 'd'
        case default
          write(u6,'(1X,A)') 'Read_Guess_Occ: unknown orbital occupation '//c//' (2, u, d or 0)'
          iRc = 1
          return
      end select
    end do
    if (j /= size(Occ,1,kind=iwp)) then
      write(u6,'(1X,A)') 'Read_Guess_Occ: wrong number of active orbitals in the occupations'
      iRc = 1
      return
    end if
  end do

end subroutine Read_Guess_Occ

end module RAS_Solver

