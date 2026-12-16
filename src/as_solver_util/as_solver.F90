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
!  AS_Solver
!
!> @brief
!>   The interface between an MCSCF program and an active-space (CI,
!>   DMRG, SHCI, ...) solver.
!>
!> @details
!> This module is the firewall between the MCSCF code (RASSCF) and the
!> solvers. Everything that crosses it is plain data:
!>
!>   - AS_Problem_t: the active space, the integrals in the current
!>     orbitals and the state of the macro iteration (MCSCF -> solver),
!>   - energies, AS_Info_t and state density matrices (solver -> MCSCF),
!>   - the solver's own input, as lines of text in "key = value" style
!>     (the RGINput block of RASSCF, the DMRGSettings block of DMRGSCF),
!>     which the MCSCF code passes on without reading it.
!>
!> A solver extends AS_Solver_t. It must provide setup, solve and
!> state_rdms; every other procedure is an optional capability with a
!> default meaning "not available". A solver never uses the MCSCF
!> program's modules, and the MCSCF program never tests which solver it
!> is talking to, only what the solver can do.
!>
!> Saved state (save_state/restore_state, optional): what the solver
!> needs so that the next solve starts as it would have at the moment of
!> save_state: for a CI solver the CI vectors of all roots (no RDMs, no
!> integrals). The solver owns the one saved copy; save_state replaces it,
!> restore_state keeps it, finalize frees it. Both report whether they
!> did it (default: .false., not available); the caller defines what
!> happens otherwise.
!>
!> CI operations (optional; for optimizers that treat the CI coefficients
!> themselves, e.g. the coupled orbital-CI (one-step) optimizer). Every
!> one reports whether it did it (default: .false., not available):
!>   - ci_length(): the length n of one CI vector in the solver's own
!>     basis; 0 = no access, and ci_no_access() then says why (e.g. "not
!>     in parallel runs"), for the caller's message.
!>   - get_ci_vector(iState,c), put_ci_vector(iState,c): the vector of
!>     state iState (1, ..., Problem%nStates) of the current solution;
!>     put makes c the vector of that state (and the start of the next
!>     solve).
!>   - ci_sigma(h1,g2,c,s): s = H c for the active-space operator
!>       H = sum_tu h1_tu E_tu + 1/2 sum_tuvx g2_tuvx (E_tu E_vx - delta_uv E_tx),
!>     h1 and g2 in the layout of Problem%h1 and Problem%g2 (below), any
!>     values (not necessarily the integrals of the problem). The solver
!>     adds no constant: a constant the caller puts on the diagonal of h1
!>     (RASSCF's h1 carries E_Core/N_act there) ends up in c.(H c).
!>     Elements outside the symmetry of the states must be zero.
!>   - ci_hdiag(h1,g2,d): an approximation of the diagonal of that H in the
!>     solver's basis, good enough to precondition (not necessarily the
!>     exact diagonal; the native solver gives its configuration average).
!>   - ci_transition_rdms(L,R,D,P): the densities between the bra L and the
!>     ket R (vectors of the states' symmetry): D(t+(u-1)*nOrb) = <L|E_tu|R>
!>     (square, nOrb**2) and P(iTri(tu,vx)) = <L|E_tu E_vx - delta_uv E_tx|R>
!>     with the square pair index tu = t+(u-1)*nOrb, packed over tu >= vx
!>     (nTri(nOrb**2)); not symmetrized. L = R gives the state densities.
!>
!> Orbitals are ordered by irrep (nOrb_Irrep). Density matrices and
!> integrals are packed as in RASSCF: 1-RDMs and h1 as lower triangles
!> (nOrb*(nOrb+1)/2), 2-RDMs and g2 as triangles of orbital-pair
!> triangles (nPair*(nPair+1)/2, nPair = nOrb*(nOrb+1)/2).
!***********************************************************************

#include "macros.fh"

module AS_Solver

use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Zero, One
use Definitions, only: wp, iwp, u6

implicit none
private

integer(kind=iwp), parameter :: AS_Line_Len = 500

!> What the solver is asked to do (MCSCF -> solver)
type AS_Problem_t
  ! The active space (fixed during a calculation)
  integer(kind=iwp) :: nIrrep = 1             !< irreps of the point group
  integer(kind=iwp) :: nOrb_Irrep(8) = 0      !< active orbitals in each irrep
  integer(kind=iwp) :: nOrb = 0               !< active orbitals in total
  integer(kind=iwp) :: nElec = 0              !< active electrons
  integer(kind=iwp) :: Spin2 = 0              !< 2S
  integer(kind=iwp) :: Irrep = 1              !< symmetry of the states (1-based)
  integer(kind=iwp) :: nStates = 1            !< states to compute: 1, ..., nStates
  integer(kind=iwp), allocatable :: Target_State(:)    !< states in the state average
  real(kind=wp), allocatable :: Weight(:)               !< their weights
  !> Initial occupations (nOrb,nStates), one character per orbital:
  !> '0' empty, '2' doubly, 'u'/'d' alpha/beta, '1' singly (spin free);
  !> unallocated if none were given
  character, allocatable :: Guess_Occ(:,:)
  real(kind=wp) :: E_Thr = 1.0e-8_wp          !< energy convergence threshold of the MCSCF
  ! The integrals in the current orbitals
  real(kind=wp), allocatable :: h1(:)         !< one-electron integrals incl. core interaction
  real(kind=wp), allocatable :: g2(:)         !< two-electron integrals (tu|vx)
  real(kind=wp) :: E_Core = Zero              !< core energy
  !> Active-space Fock matrix (nOrb,nOrb) in the current orbitals, when
  !> the MCSCF has one (for solvers preparing perturbation theory)
  real(kind=wp), allocatable :: Fock(:,:)
  ! The macro iteration
  integer(kind=iwp) :: Iteration = 0
  !> 0: orbitals are being optimized, 1: orbitals converged (pseudo-
  !> natural), 2: final solution with the final orbitals
  integer(kind=iwp) :: Stage = 0
  logical(kind=iwp) :: CI_Only = .false.      !< no orbital optimization at all
  logical(kind=iwp) :: Restart = .false.      !< the solver has run before in this calculation
  logical(kind=iwp) :: Canonical = .false.    !< the final orbitals are pseudo-canonical
  real(kind=wp) :: Max_Rotation = Zero        !< largest orbital rotation of the last step
  real(kind=wp) :: Max_Gradient = Zero        !< largest orbital gradient element of the last step
  ! What the MCSCF needs back
  logical(kind=iwp) :: Need_2RDM = .true.
  logical(kind=iwp) :: Need_Spin_Density = .true.
  !> A multireference perturbation theory follows: prepare what it needs
  !> from the solver (e.g. higher-order density matrices)
  logical(kind=iwp) :: Prepare_PT2 = .false.
end type AS_Problem_t

!> How the solution went (solver -> MCSCF)
type AS_Info_t
  integer(kind=iwp) :: nMicro = 0             !< micro iterations (Davidson steps, sweeps, ...)
  character(len=80) :: Summary = ''           !< one line for the iteration printout
  logical(kind=iwp) :: Have_2RDM = .true.     !< the 2-RDMs are available
  logical(kind=iwp) :: Have_Spin_Density = .true. !< the spin densities are meaningful
end type AS_Info_t

type, abstract :: AS_Solver_t
contains
  procedure(Setup_t), deferred :: setup
  procedure(Solve_t), deferred :: solve
  procedure(State_RDMs_t), deferred :: state_rdms
  procedure :: label => Default_Label
  procedure :: print_settings => Default_Print_Settings
  procedure :: energy_tolerance => Default_Energy_Tolerance
  procedure :: has_ci_vectors => No
  procedure :: follows_orbital_rotation => No
  procedure :: output_orbitals => Default_Output_Orbitals
  procedure :: has_reference => Default_Has_Reference
  procedure :: reference_overlap => Default_Reference_Overlap
  procedure :: store_reference => Default_Store_Reference
  procedure :: has_state_files => No
  procedure :: state_file => Default_State_File
  procedure :: finish_iteration => Default_Finish_Iteration
  procedure :: finalize => Default_Finalize
  procedure :: save_state => Default_Save_State
  procedure :: restore_state => Default_Restore_State
  procedure :: ci_length => Default_CI_Length
  procedure :: ci_no_access => Default_CI_No_Access
  procedure :: get_ci_vector => Default_Get_CI_Vector
  procedure :: put_ci_vector => Default_Put_CI_Vector
  procedure :: ci_sigma => Default_CI_Sigma
  procedure :: ci_hdiag => Default_CI_HDiag
  procedure :: ci_transition_rdms => Default_CI_Transition_RDMs
end type AS_Solver_t

abstract interface
  !> Once, before the first solve: the active space (no integrals yet)
  !> and the solver's own input lines. iRc /= 0 rejects the input.
  subroutine Setup_t(this,Problem,Options,iRc)
    import :: AS_Solver_t, AS_Problem_t, iwp
    class(AS_Solver_t), intent(inout) :: this
    type(AS_Problem_t), intent(in) :: Problem
    character(len=*), intent(in) :: Options(:)
    integer(kind=iwp), intent(out) :: iRc
  end subroutine Setup_t
  !> Solve for states 1, ..., Problem%nStates
  subroutine Solve_t(this,Problem,Energy,Info)
    import :: AS_Solver_t, AS_Problem_t, AS_Info_t, wp
    class(AS_Solver_t), intent(inout) :: this
    type(AS_Problem_t), intent(in) :: Problem
    real(kind=wp), intent(out) :: Energy(:)
    type(AS_Info_t), intent(out) :: Info
  end subroutine Solve_t
  !> Density matrices of state iState of the current solution, in the
  !> current orbitals: 1-RDM D, spin 1-RDM DS (packed, in arrays of at
  !> least nOrb**2), symmetric and antisymmetric 2-RDM P and PA (packed).
  !> The arrays are zero on entry.
  subroutine State_RDMs_t(this,iState,D,DS,P,PA)
    import :: AS_Solver_t, iwp, wp
    class(AS_Solver_t), intent(inout) :: this
    integer(kind=iwp), intent(in) :: iState
    real(kind=wp), intent(inout) :: D(:), DS(:), P(:), PA(:)
  end subroutine State_RDMs_t
end interface

!> The solver input as given by the user (filled by the input reader of
!> the MCSCF program, consumed by the solver's setup)
character(len=16) :: AS_Input_Name = ''
character(len=AS_Line_Len), allocatable :: AS_Input_Lines(:)

public :: AS_Get_Option, AS_Info_t, AS_Input_Free, AS_Input_Lines, AS_Input_Name, AS_Is_True, AS_Line_Len, AS_Option_Pairs, &
          AS_Prepend_Lines, AS_Problem_t, AS_Read_Block, AS_Solver_t, AS_Unknown_Options

contains

! ----------------------------------------------------------------------
! Defaults of the optional capabilities

!> Short name of the kind of wave function, for printing ('CI', 'DMRG', ...)
function Default_Label(this) result(Label)
  class(AS_Solver_t), intent(in) :: this
  character(len=8) :: Label
  Label = 'CI'
  unused_var(this)
end function Default_Label

!> Print the solver settings in the input section of the output
subroutine Default_Print_Settings(this,Lu,Problem)
  class(AS_Solver_t), intent(in) :: this
  integer(kind=iwp), intent(in) :: Lu
  type(AS_Problem_t), intent(in) :: Problem
  unused_var(this)
  unused_var(Lu)
  unused_var(Problem)
end subroutine Default_Print_Settings

!> How well the solver's energy agrees with the MCSCF energy expression
!> evaluated from its density matrices
function Default_Energy_Tolerance(this) result(Tol)
  class(AS_Solver_t), intent(in) :: this
  real(kind=wp) :: Tol
  Tol = 1.0e-10_wp
  unused_var(this)
end function Default_Energy_Tolerance

!> Used for "has_ci_vectors": the states are CI vectors that the MCSCF
!> program may read and print (only the program's own CI); and for
!> "follows_orbital_rotation": the wave function can be transformed to
!> rotated orbitals, so the MCSCF may change to (pseudo-)natural orbitals;
!> and for "has_state_files": each state is kept in a file (state_file) that
!> later programs need, e.g. an MPS checkpoint.
function No(this) result(Res)
  class(AS_Solver_t), intent(in) :: this
  logical(kind=iwp) :: Res
  Res = .false.
  unused_var(this)
end function No

!> Output orbitals the solver needs (OUTOrbitals type): 0 no preference,
!> 1 average (keep the active orbitals), 2 pseudo-canonical
function Default_Output_Orbitals(this) result(iOrbTyp)
  class(AS_Solver_t), intent(in) :: this
  integer(kind=iwp) :: iOrbTyp
  iOrbTyp = 0
  unused_var(this)
end function Default_Output_Orbitals

!> Is there a stored reference state to compare with (reference_overlap)?
function Default_Has_Reference(this) result(Res)
  class(AS_Solver_t), intent(inout) :: this
  logical(kind=iwp) :: Res
  Res = .false.
  unused_var(this)
end function Default_Has_Reference

!> |<state iState|reference>|, negative if not available
function Default_Reference_Overlap(this,iState) result(q)
  class(AS_Solver_t), intent(inout) :: this
  integer(kind=iwp), intent(in) :: iState
  real(kind=wp) :: q
  q = -One
  unused_var(this)
  unused_var(iState)
end function Default_Reference_Overlap

!> Keep a copy of the solver state (see the module header); .false.: not available
function Default_Save_State(this) result(Done)
  class(AS_Solver_t), intent(inout) :: this
  logical(kind=iwp) :: Done
  Done = .false.
  unused_var(this)
end function Default_Save_State

!> Back to the state of the last save_state; .false.: not available (or nothing saved)
function Default_Restore_State(this) result(Done)
  class(AS_Solver_t), intent(inout) :: this
  logical(kind=iwp) :: Done
  Done = .false.
  unused_var(this)
end function Default_Restore_State

!> Length of one CI vector (see the module header); 0: no access
function Default_CI_Length(this) result(n)
  class(AS_Solver_t), intent(in) :: this
  integer(kind=iwp) :: n
  n = 0
  unused_var(this)
end function Default_CI_Length

!> Why ci_length() is 0 (one line for the caller's message)
function Default_CI_No_Access(this) result(Why)
  class(AS_Solver_t), intent(in) :: this
  character(len=80) :: Why
  Why = 'the active-space solver has no CI operations'
  unused_var(this)
end function Default_CI_No_Access

!> The CI vector of state iState; .false.: not available
function Default_Get_CI_Vector(this,iState,c) result(Done)
  class(AS_Solver_t), intent(inout) :: this
  integer(kind=iwp), intent(in) :: iState
  real(kind=wp), intent(out) :: c(:)
  logical(kind=iwp) :: Done
  Done = .false.
  c(:) = Zero
  unused_var(this)
  unused_var(iState)
end function Default_Get_CI_Vector

!> c becomes the CI vector of state iState; .false.: not available
function Default_Put_CI_Vector(this,iState,c) result(Done)
  class(AS_Solver_t), intent(inout) :: this
  integer(kind=iwp), intent(in) :: iState
  real(kind=wp), intent(in) :: c(:)
  logical(kind=iwp) :: Done
  Done = .false.
  unused_var(this)
  unused_var(iState)
  unused_var(c)
end function Default_Put_CI_Vector

!> s = H c with the operator (h1, g2) (see the module header); .false.: not available
function Default_CI_Sigma(this,h1,g2,c,s) result(Done)
  class(AS_Solver_t), intent(inout) :: this
  real(kind=wp), intent(in) :: h1(:), g2(:), c(:)
  real(kind=wp), intent(out) :: s(:)
  logical(kind=iwp) :: Done
  Done = .false.
  s(:) = Zero
  unused_var(this)
  unused_var(h1)
  unused_var(g2)
  unused_var(c)
end function Default_CI_Sigma

!> The diagonal of the operator (h1, g2) (see the module header); .false.: not available
function Default_CI_HDiag(this,h1,g2,d) result(Done)
  class(AS_Solver_t), intent(inout) :: this
  real(kind=wp), intent(in) :: h1(:), g2(:)
  real(kind=wp), intent(out) :: d(:)
  logical(kind=iwp) :: Done
  Done = .false.
  d(:) = Zero
  unused_var(this)
  unused_var(h1)
  unused_var(g2)
end function Default_CI_HDiag

!> Transition densities <L|...|R> (see the module header); .false.: not available
function Default_CI_Transition_RDMs(this,L,R,D,P) result(Done)
  class(AS_Solver_t), intent(inout) :: this
  real(kind=wp), intent(in) :: L(:), R(:)
  real(kind=wp), intent(out) :: D(:), P(:)
  logical(kind=iwp) :: Done
  Done = .false.
  D(:) = Zero
  P(:) = Zero
  unused_var(this)
  unused_var(L)
  unused_var(R)
end function Default_CI_Transition_RDMs

!> Make state iState the reference
subroutine Default_Store_Reference(this,iState)
  class(AS_Solver_t), intent(inout) :: this
  integer(kind=iwp), intent(in) :: iState
  unused_var(this)
  unused_var(iState)
end subroutine Default_Store_Reference

!> Name of the file (or directory) holding state iState, blank if none
function Default_State_File(this,iState) result(Name)
  class(AS_Solver_t), intent(in) :: this
  integer(kind=iwp), intent(in) :: iState
  character(len=256) :: Name
  Name = ''
  unused_var(this)
  unused_var(iState)
end function Default_State_File

!> After the density matrices of an iteration have been collected
subroutine Default_Finish_Iteration(this,Problem)
  class(AS_Solver_t), intent(inout) :: this
  type(AS_Problem_t), intent(in) :: Problem
  unused_var(this)
  unused_var(Problem)
end subroutine Default_Finish_Iteration

!> At the end of the MCSCF calculation
subroutine Default_Finalize(this,Problem)
  class(AS_Solver_t), intent(inout) :: this
  type(AS_Problem_t), intent(in) :: Problem
  unused_var(this)
  unused_var(Problem)
end subroutine Default_Finalize

! ----------------------------------------------------------------------
! Helpers for solver input

!> Read an input block of free lines from unit Lu up to (not including)
!> a line starting with one of the End markers (case insensitive). Lines
!> is (re)allocated with mma_allocate; the caller frees it with
!> mma_deallocate (AS_Input_Free for AS_Input_Lines).
subroutine AS_Read_Block(Lu,End_Markers,Lines,iRc)
  integer(kind=iwp), intent(in) :: Lu
  character(len=*), intent(in) :: End_Markers(:)
  character(len=AS_Line_Len), allocatable, intent(inout) :: Lines(:)
  integer(kind=iwp), intent(out) :: iRc
  integer(kind=iwp) :: i, io, n
  character(len=AS_Line_Len) :: Line, Up
  character(len=AS_Line_Len), allocatable :: Tmp(:)

  iRc = 0
  call mma_allocate(Tmp,16,Label='AS_Read_Tmp')
  n = 0
  do
    read(Lu,'(A)',iostat=io) Line
    if (io /= 0) then
      iRc = 1
      exit
    end if
    Line = adjustl(Line)
    Up = Line
    call UpCase(Up)
    if (any([(Up(1:len_trim(End_Markers(i),kind=iwp)) == End_Markers(i),i=1,size(End_Markers,kind=iwp))])) exit
    if (Line == '') cycle
    n = n+1
    if (n > size(Tmp,kind=iwp)) call Grow(Tmp)
    Tmp(n) = Line
  end do
  call mma_deallocate(Lines,safe='*')
  call mma_allocate(Lines,n,Label='AS_Lines')
  Lines(:) = Tmp(1:n)
  call mma_deallocate(Tmp)

  contains

  !> Double the size of A, keeping its contents
  subroutine Grow(A)
    character(len=AS_Line_Len), allocatable, intent(inout) :: A(:)
    integer(kind=iwp) :: m
    character(len=AS_Line_Len), allocatable :: B(:)
    m = size(A,kind=iwp)
    call mma_allocate(B,m,Label='AS_Grow')
    B(:) = A(:)
    call mma_deallocate(A)
    call mma_allocate(A,2*m,Label='AS_Read_Tmp')
    A(1:m) = B(:)
    call mma_deallocate(B)
  end subroutine Grow

end subroutine AS_Read_Block

!> Put the lines Front before the lines of Lines (allocated or not; the
!> result is allocated with mma_allocate)
subroutine AS_Prepend_Lines(Front,Lines)
  character(len=*), intent(in) :: Front(:)
  character(len=AS_Line_Len), allocatable, intent(inout) :: Lines(:)
  integer(kind=iwp) :: m, n
  character(len=AS_Line_Len), allocatable :: Tmp(:)
  m = size(Front,kind=iwp)
  n = 0
  if (allocated(Lines)) n = size(Lines,kind=iwp)
  call mma_allocate(Tmp,m+n,Label='AS_Prepend')
  Tmp(1:m) = Front(:)
  if (n > 0) Tmp(m+1:m+n) = Lines(:)
  call mma_deallocate(Lines,safe='*')
  call mma_allocate(Lines,m+n,Label='AS_Lines')
  Lines(:) = Tmp(:)
  call mma_deallocate(Tmp)
end subroutine AS_Prepend_Lines

!> Free the solver input AS_Input_Lines (if any) and clear AS_Input_Name
subroutine AS_Input_Free()
  call mma_deallocate(AS_Input_Lines,safe='*')
  AS_Input_Name = ''
end subroutine AS_Input_Free

!> The input lines as (key, value) pairs (allocated with mma_allocate;
!> the caller frees them with mma_deallocate). The input reader turns
!> "key = value" into the two lines "key" and "value"; a line holding
!> "key = value" itself is split here as well. Keys are lower case
!> unless Keep_Case is .true.
subroutine AS_Option_Pairs(Lines,Keys,Values,Keep_Case)
  character(len=*), intent(in) :: Lines(:)
  character(len=AS_Line_Len), allocatable, intent(inout) :: Keys(:), Values(:)
  logical(kind=iwp), intent(in), optional :: Keep_Case
  integer(kind=iwp) :: i, ie, n
  logical(kind=iwp) :: Lower

  Lower = .true.
  if (present(Keep_Case)) Lower = .not. Keep_Case
  ! number of pairs
  n = 0
  i = 1
  do while (i <= size(Lines,kind=iwp))
    n = n+1
    if (index(Lines(i),'=',kind=iwp) > 0) then
      i = i+1
    else
      i = i+2
    end if
  end do
  call mma_deallocate(Keys,safe='*')
  call mma_deallocate(Values,safe='*')
  call mma_allocate(Keys,n,Label='AS_Keys')
  call mma_allocate(Values,n,Label='AS_Values')
  n = 0
  i = 1
  do while (i <= size(Lines,kind=iwp))
    n = n+1
    ie = index(Lines(i),'=',kind=iwp)
    if (ie > 0) then
      Keys(n) = adjustl(Lines(i)(1:ie-1))
      Values(n) = adjustl(Lines(i)(ie+1:))
      i = i+1
    else
      Keys(n) = adjustl(Lines(i))
      Values(n) = ''
      if (i < size(Lines,kind=iwp)) Values(n) = adjustl(Lines(i+1))
      i = i+2
    end if
    if (Lower) call LoCase(Keys(n))
  end do
end subroutine AS_Option_Pairs

!> Value Opt_Val of option Key (lower case) in Lines; Found tells if it is there
subroutine AS_Get_Option(Lines,Key,Opt_Val,Found)
  character(len=*), intent(in) :: Lines(:), Key
  character(len=*), intent(out) :: Opt_Val
  logical(kind=iwp), intent(out) :: Found
  integer(kind=iwp) :: i
  character(len=AS_Line_Len), allocatable :: Keys(:), Values(:)

  call AS_Option_Pairs(Lines,Keys,Values)
  Found = .false.
  Opt_Val = ''
  do i=1,size(Keys,kind=iwp)
    if (Keys(i) == Key) then
      Opt_Val = Values(i)
      Found = .true.
    end if
  end do
  call mma_deallocate(Keys)
  call mma_deallocate(Values)
end subroutine AS_Get_Option

!> Report options that are not in Known; returns the number of them
function AS_Unknown_Options(Lines,Known,Solver) result(nUnknown)
  character(len=*), intent(in) :: Lines(:), Known(:), Solver
  integer(kind=iwp) :: nUnknown
  integer(kind=iwp) :: i
  character(len=AS_Line_Len), allocatable :: Keys(:), Values(:)

  call AS_Option_Pairs(Lines,Keys,Values)
  nUnknown = 0
  do i=1,size(Keys,kind=iwp)
    if (any(Known(:) == Keys(i))) cycle
    nUnknown = nUnknown+1
    write(u6,'(1X,A)') 'Unknown '//Solver//' option: '//trim(Keys(i))
  end do
  if (nUnknown > 0) write(u6,'(1X,A)') 'Known '//Solver//' options: '//Join(Known)
  call mma_deallocate(Keys)
  call mma_deallocate(Values)

  contains

  function Join(Words) result(Text)
    character(len=*), intent(in) :: Words(:)
    character(len=:), allocatable :: Text
    integer(kind=iwp) :: j
    Text = trim(Words(1))
    do j=2,size(Words,kind=iwp)
      Text = Text//', '//trim(Words(j))
    end do
  end function Join

end function AS_Unknown_Options

!> Whether an option value means "true"
pure function AS_Is_True(Opt_Val) result(Res)
  character(len=*), intent(in) :: Opt_Val
  logical(kind=iwp) :: Res
  character(len=8) :: V
  V = adjustl(Opt_Val)
  Res = any(V == ['true    ','TRUE    ','True    ','1       ','yes     ','YES     ','on      ','ON      ','.true.  ','.TRUE.  '])
end function AS_Is_True

end module AS_Solver
