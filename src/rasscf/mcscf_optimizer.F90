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
!  MCSCF_Optimizer
!
!> @brief
!>   The optimizer of the orbitals and the CI coefficients of RASSCF.
!>
!> @details
!> The driver (Optimize in RASSCF) runs the macro iterations of the
!> optimizer selected with the keyword OPTImizer:
!>   TWOStep  (default) a CI step with fixed orbitals, then an orbital
!>            step with fixed CI coefficients, until convergence.
!>   SECOnd   second-order (Werner-Meyer-Knowles) macro iterations: per
!>            macro iteration, micro iterations on the second-order energy
!>            expansion in the orbital rotations with CI steps for the
!>            second-order Hamiltonian (uncoupled, Kreplin-Knowles-Werner
!>            2019, Sec. III), see SO_WMK_Step.
!> The orbital step is behind Orbital_Step_t: SX_Step_t, the super-CI step
!> of SXCTL (with its quasi-Newton updates), or the second-order step. The CI step is the AS_Solver interface
!> (as_ci_step), so the optimizer does not depend on the CI solver.

#include "macros.fh"

module MCSCF_Optimizer

use rasscf_global, only: NACPAR, NACPR2
use Orbital_Spaces, only: nTot, nTot1, nTot2
use Definitions, only: wp, iwp, u6

implicit none
private

!> Optimizer types
integer(kind=iwp), parameter :: Two_Step = 1, Second_Order = 2
!> Second-order methods (Optimizer_Type = Second_Order): WMK (Werner-Meyer-
!> Knowles micro iterations with CI steps) and SO-SCI (Kreplin-Knowles-Werner
!> 2020); SO_Recommended is the one OPTImizer = SECOnd selects: SO-SCI (with
!> Cholesky/RI its integrals come from Fock_Build, so an iteration costs about
!> as much as a super-CI iteration; WMK iterations cost more, increasingly so
!> for larger basis sets)
integer(kind=iwp), parameter :: SO_WMK = 1, SO_SOSCI = 2, SO_Recommended = SO_SOSCI
!> The fully coupled one-step method (orbitals and CI in one AH step;
!> development only, MOLCAS_SO_STEP=ONESTEP, not an OPTImizer value yet)
integer(kind=iwp), parameter :: SO_COUPLED = 3
!> The names after OPTImizer (first four characters significant) and what
!> each selects: Opt_Type (Optimizer_Type) and Opt_Method (SO_Method; not used
!> by TWOStep)
integer(kind=iwp), parameter :: Opt_Method(4) = [SO_Recommended,SO_Recommended,SO_SOSCI,SO_WMK], &
                                Opt_Type(4) = [Two_Step,Second_Order,Second_Order,Second_Order]
character(len=8), parameter :: Optimizer_Names(4) = ['twostep ','second  ','sosci   ','wmk     ']

integer(kind=iwp) :: Optimizer_Type = Two_Step, SO_Method = SO_Recommended
!> the name chosen after OPTImizer (index into Optimizer_Names)
integer(kind=iwp) :: Optimizer_Choice = 1
!> TRUEmin: second-order steps to the true minimum, without the active-space
!> guard (may leave the active space of the starting orbitals)
logical(kind=iwp) :: True_Min = .false.
!> Request from an orbital step to SXCTL to restart its quasi-Newton history
!> (its update vectors refer to orbitals of iterations that the step has
!> undone, e.g. a rejection by the active-space guard of SECOnd); SXCTL
!> clears it again
logical(kind=iwp) :: SX_Reset_QN = .false.

!> An orbital step: new orbitals from the current orbitals, densities
!> and Fock matrices. THMAX is the largest rotation angle; a step that
!> does not rotate (final iteration, IFINAL=1) leaves it unchanged.
type, abstract :: Orbital_Step_t
contains
  procedure(Step_I), deferred :: step
  procedure(Label_I), deferred :: label
  !> .true. in the iteration in which the step restored earlier orbitals (and
  !> CI vectors) instead of taking a step, e.g. a rejection by the active-space
  !> guard of SECOnd; for code that keeps state of its own across iterations
  procedure :: restored => Default_Restored
  !> frees what the step keeps across iterations (memory of the mma registry);
  !> called by Free_Orbital_Step, so also when the macro loop ends without a
  !> final iteration (e.g. RASSCF stops on divergence)
  procedure :: free => Default_Free
end type Orbital_Step_t

abstract interface
  subroutine Step_I(this,CMO,OCC,D,P,PA,FI,FA,D1A,THMAX,IFINAL)
    import :: Orbital_Step_t, NACPAR, NACPR2, nTot, nTot1, nTot2, wp, iwp
    class(Orbital_Step_t), intent(inout) :: this
    real(kind=wp), intent(inout) :: CMO(nTot2), OCC(nTot), P(NACPR2), FI(nTot1), FA(nTot1), THMAX
    real(kind=wp), intent(in) :: D(NACPAR), PA(NACPR2), D1A(nTot2)
    integer(kind=iwp), intent(in) :: IFINAL
  end subroutine Step_I
  function Label_I(this) result(Label)
    import :: Orbital_Step_t
    class(Orbital_Step_t), intent(in) :: this
    character(len=16) :: Label
  end function Label_I
end interface

!> The super-CI orbital step (SXCTL)
type, extends(Orbital_Step_t) :: SX_Step_t
contains
  procedure :: step => SX_Step
  procedure :: label => SX_Label
end type SX_Step_t

class(Orbital_Step_t), allocatable :: Orbital_Step

public :: Create_Orbital_Step, Free_Orbital_Step, Optimizer_Label, Optimizer_Type, Orbital_Step, Orbital_Step_Run, Orbital_Step_t, &
          Second_Order, Set_Optimizer, Set_Optimizer_Dev, SO_COUPLED, SO_Method, SO_SOSCI, SO_WMK, SX_Reset_QN, True_Min, Two_Step

contains

!> Select the optimizer by name (OPTImizer); iRc /= 0 for an unknown name
subroutine Set_Optimizer(Name,iRc)
  character(len=*), intent(in) :: Name
  integer(kind=iwp), intent(out) :: iRc
  integer(kind=iwp) :: i
  character(len=len(Name)) :: LName

  LName = adjustl(Name)
  call LoCase(LName)
  iRc = 0
  ! the first four characters are enough, as for the keywords
  do i=1,size(Optimizer_Names,kind=iwp)
    if (LName(1:4) == Optimizer_Names(i)(1:4)) then
      Optimizer_Choice = i
      Optimizer_Type = Opt_Type(i)
      SO_Method = Opt_Method(i)
      return
    end if
  end do
  write(u6,'(1X,A)') 'Unknown optimizer '''//trim(adjustl(Name))//''' after OPTImizer; known:'
  do i=1,size(Optimizer_Names,kind=iwp)
    write(u6,'(3X,A)') trim(Optimizer_Names(i))
  end do
  iRc = 1
end subroutine Set_Optimizer

function Optimizer_Label() result(Label)
  character(len=8) :: Label
  Label = Optimizer_Names(Optimizer_Choice)
  if ((Optimizer_Type == Second_Order) .and. (SO_Method == SO_COUPLED)) Label = 'onestep'
end function Optimizer_Label

!> Environment variable MOLCAS_SO_STEP, development only (not in the manual;
!> for stress tests over the whole test set): the values WMK and SOSCI (any
!> case) override the optimizer chosen in the input, as OPTImizer with that
!> name would; ONESTEP selects the one-step method (SO_COUPLED, no input
!> value yet; test additional/842 selects it this way: do not remove the
!> value without moving that test to the keyword that replaces it). The value
!> AH is read in SO_AH_Requested (so_ah_step.F90); unset or any other value:
!> no effect.
subroutine Set_Optimizer_Dev()
  integer(kind=iwp) :: iRc, iStat, Length
  character(len=8) :: Val
  call get_environment_variable('MOLCAS_SO_STEP',Val,Length,iStat)
  if (iStat /= 0) return
  call LoCase(Val)
  if ((Val(1:3) == 'wmk') .or. (Val(1:5) == 'sosci')) call Set_Optimizer(Val,iRc)
  if (Val(1:7) == 'onestep') then
    call Set_Optimizer('sosci',iRc)
    SO_Method = SO_COUPLED
  end if
end subroutine Set_Optimizer_Dev

!> The orbital step of the selected optimizer
subroutine Create_Orbital_Step()
  call Free_Orbital_Step()
  select case (Optimizer_Type)
    case default
      allocate(SX_Step_t :: Orbital_Step)
  end select
end subroutine Create_Orbital_Step

subroutine Free_Orbital_Step()
  if (allocated(Orbital_Step)) then
    call Orbital_Step%free()
    deallocate(Orbital_Step)
  end if
end subroutine Free_Orbital_Step

!> One step of the selected orbital step (Orbital_Step%step). Callers inside
!> internal procedures use this module procedure instead of the type-bound
!> call (classic ifort 13 aborts on the latter).
subroutine Orbital_Step_Run(CMO,OCC,D,P,PA,FI,FA,D1A,THMAX,IFINAL)
  real(kind=wp), intent(inout) :: CMO(nTot2), OCC(nTot), P(NACPR2), FI(nTot1), FA(nTot1), THMAX
  real(kind=wp), intent(in) :: D(NACPAR), PA(NACPR2), D1A(nTot2)
  integer(kind=iwp), intent(in) :: IFINAL
  call Orbital_Step%step(CMO,OCC,D,P,PA,FI,FA,D1A,THMAX,IFINAL)
end subroutine Orbital_Step_Run

subroutine SX_Step(this,CMO,OCC,D,P,PA,FI,FA,D1A,THMAX,IFINAL)
  class(SX_Step_t), intent(inout) :: this
  real(kind=wp), intent(inout) :: CMO(nTot2), OCC(nTot), P(NACPR2), FI(nTot1), FA(nTot1), THMAX
  real(kind=wp), intent(in) :: D(NACPAR), PA(NACPR2), D1A(nTot2)
  integer(kind=iwp), intent(in) :: IFINAL
  call SXCTL(CMO,OCC,D,P,PA,FI,FA,D1A,THMAX,IFINAL)
  unused_var(this)
end subroutine SX_Step

function SX_Label(this) result(Label)
  class(SX_Step_t), intent(in) :: this
  character(len=16) :: Label
  Label = 'super-CI'
  unused_var(this)
end function SX_Label

!> Default: an orbital step never restores earlier orbitals
function Default_Restored(this) result(Res)
  class(Orbital_Step_t), intent(in) :: this
  logical(kind=iwp) :: Res
  Res = .false.
  unused_var(this)
end function Default_Restored

!> Default: the step keeps nothing across iterations
subroutine Default_Free(this)
  class(Orbital_Step_t), intent(inout) :: this
  unused_var(this)
end subroutine Default_Free

end module MCSCF_Optimizer
