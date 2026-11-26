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
!  Dice_Solver
!
!> @brief
!>   The Dice semistochastic heat-bath CI code (S. Sharma) behind the
!>   AS_Solver interface.
!>
!> @details
!> Dice runs as an executable and exchanges files with OpenMolcas.
!> Options (RGINput / DMRGSettings, "key = value"):
!>   reference    reference determinant as an occupation string (2, u/a,
!>                d/b, 0 per orbital); may be repeated (default: the
!>                occupations of SOCC/HFOCcupation of the MCSCF input)
!>   epsilon1     variational threshold (1e-4)
!>   epsilon2     perturbative threshold (1e-5)
!>   stochastic   true: semistochastic perturbation theory
!>   sample_n     samples for the stochastic part (200)
!>   iterations   maximum number of iterations (20)
!>   restart      true: full restart from an earlier run
!***********************************************************************

#include "macros.fh"

module Dice_Solver

use AS_Solver, only: AS_Get_Option, AS_Info_t, AS_Is_True, AS_Line_Len, AS_Option_Pairs, AS_Problem_t, AS_Solver_t, &
                     AS_Unknown_Options
use Dice_Data, only: dice_eps1, dice_eps2, dice_iter, dice_restart, dice_sampleN, dice_stoc, diceocc, ISPIN, ITER, lroots, NAC, &
                     NACPAR, NACPR2, NACTEL, NASH, nref_dice, NSYM, STSYM
use Dice_Data, only: Data_Energy => Energy
use stdalloc, only: mma_allocate, mma_deallocate
use Definitions, only: wp, iwp, u6

implicit none
private

type, extends(AS_Solver_t) :: Dice_Solver_t
  logical(kind=iwp) :: Has_Run = .false.
contains
  procedure :: setup => Dice_Setup
  procedure :: solve => Dice_Solve
  procedure :: state_rdms => Dice_State_RDMs
  procedure :: label => Dice_Label
  procedure :: print_settings => Dice_Print_Settings
  procedure :: energy_tolerance => Dice_Energy_Tolerance
end type Dice_Solver_t

character(len=10), parameter :: Known(7) = ['reference ','epsilon1  ','epsilon2  ','stochastic','sample_n  ','iterations', &
                                              'restart   ']

public :: Dice_Solver_t

contains

subroutine Dice_Setup(this,Problem,Options,iRc)
  class(Dice_Solver_t), intent(inout) :: this
  type(AS_Problem_t), intent(in) :: Problem
  character(len=*), intent(in) :: Options(:)
  integer(kind=iwp), intent(out) :: iRc
  integer(kind=iwp) :: i, io, j
  character(len=AS_Line_Len) :: Text
  character(len=AS_Line_Len), allocatable :: Keys(:), Values(:)
  logical(kind=iwp) :: Found

  iRc = 0
  this%Has_Run = .false.
  NSYM = Problem%nIrrep
  NASH(:) = Problem%nOrb_Irrep(:)
  NAC = Problem%nOrb
  NACPAR = (NAC*(NAC+1))/2
  NACPR2 = (NACPAR*(NACPAR+1))/2
  NACTEL = Problem%nElec
  ISPIN = Problem%Spin2+1
  STSYM = Problem%Irrep
  lroots = Problem%nStates

  if (AS_Unknown_Options(Options,Known,'Dice') > 0) iRc = 1

  ! Reference determinants
  nref_dice = 0
  diceocc(:) = ''
  call AS_Option_Pairs(Options,Keys,Values)
  do i=1,size(Keys)
    if (Keys(i) /= 'reference') cycle
    if (nref_dice == size(diceocc)) then
      write(u6,'(1X,A)') 'Dice: too many reference determinants'
      iRc = 1
      exit
    end if
    nref_dice = nref_dice+1
    diceocc(nref_dice) = Values(i)
    call molcas2dice(diceocc(nref_dice))
  end do
  if ((nref_dice == 0) .and. allocated(Problem%Guess_Occ)) then
    do j=1,min(size(Problem%Guess_Occ,2),size(diceocc))
      nref_dice = nref_dice+1
      diceocc(nref_dice) = ''
      do i=1,NAC
        diceocc(nref_dice)(i:i) = Problem%Guess_Occ(i,j)
      end do
      call molcas2dice(diceocc(nref_dice))
    end do
  end if
  if (nref_dice == 0) then
    write(u6,'(1X,A)') 'Dice: at least one reference determinant is required (option reference, or SOCC)'
    iRc = 1
  end if

  dice_eps1 = 1.0e-4_wp
  call AS_Get_Option(Options,'epsilon1',Text,Found)
  if (Found) read(Text,*,iostat=io) dice_eps1
  dice_eps2 = 1.0e-5_wp
  call AS_Get_Option(Options,'epsilon2',Text,Found)
  if (Found) read(Text,*,iostat=io) dice_eps2
  dice_sampleN = 200
  call AS_Get_Option(Options,'sample_n',Text,Found)
  if (Found) read(Text,*,iostat=io) dice_sampleN
  dice_iter = 20
  call AS_Get_Option(Options,'iterations',Text,Found)
  if (Found) read(Text,*,iostat=io) dice_iter
  call AS_Get_Option(Options,'stochastic',Text,Found)
  dice_stoc = Found .and. AS_Is_True(Text)
  call AS_Get_Option(Options,'restart',Text,Found)
  dice_restart = Found .and. AS_Is_True(Text)
end subroutine Dice_Setup

subroutine Dice_Solve(this,Problem,Energy,Info)
  class(Dice_Solver_t), intent(inout) :: this
  type(AS_Problem_t), intent(in) :: Problem
  real(kind=wp), intent(out) :: Energy(:)
  type(AS_Info_t), intent(out) :: Info
  ITER = Problem%Iteration
  if (allocated(Data_Energy)) deallocate(Data_Energy)
  allocate(Data_Energy(lroots))
  Data_Energy(:) = 0.0_wp
  call DiceCtl(Problem%h1,Problem%g2,Problem%Stage,merge(1,0,this%Has_Run))
  this%Has_Run = .true.
  Energy(1:lroots) = Data_Energy(1:lroots)
  Info%nMicro = 0
  Info%Summary = ''
end subroutine Dice_Solve

subroutine Dice_State_RDMs(this,iState,D,DS,P,PA)
  class(Dice_Solver_t), intent(inout) :: this
  integer(kind=iwp), intent(in) :: iState
  real(kind=wp), intent(inout) :: D(:), DS(:), P(:), PA(:)
  real(kind=wp), allocatable :: Pscr(:)
  if ((NAC < 1) .or. (NACTEL < 1)) return
  call mma_allocate(Pscr,NAC**4,Label='Pscr')
  call dice_densi_rasscf(iState,D,DS,P,PA,Pscr)
  call mma_deallocate(Pscr)
  unused_var(this)
end subroutine Dice_State_RDMs

function Dice_Label(this) result(Label)
  class(Dice_Solver_t), intent(in) :: this
  character(len=8) :: Label
  Label = 'SHCI'
  unused_var(this)
end function Dice_Label

function Dice_Energy_Tolerance(this) result(Tol)
  class(Dice_Solver_t), intent(in) :: this
  real(kind=wp) :: Tol
  Tol = 1.0e-8_wp
  unused_var(this)
end function Dice_Energy_Tolerance

subroutine Dice_Print_Settings(this,Lu,Problem)
  class(Dice_Solver_t), intent(in) :: this
  integer(kind=iwp), intent(in) :: Lu
  type(AS_Problem_t), intent(in) :: Problem
  integer(kind=iwp) :: i
  write(Lu,'(6X,A)') 'Dice specifications:'
  write(Lu,'(6X,A)') '--------------------'
  write(Lu,'(6X,A)') 'Heat-bath configuration interaction (JCTC, 2017, 13, 1595)'
  write(Lu,'(6X,A,T45,L6)') 'Semistochastic algorithm',dice_stoc
  write(Lu,'(6X,A,T45,L6)') 'Full restart',dice_restart
  write(Lu,'(6X,A,T45,I6)') 'Max iterations',dice_iter
  write(Lu,'(6X,A,T45,ES10.3)') 'Epsilon1',dice_eps1
  write(Lu,'(6X,A,T45,ES10.3)') 'Epsilon2',dice_eps2
  write(Lu,'(6X,A,T45,I6)') 'SampleN',dice_sampleN
  write(Lu,'(6X,A,T45,I6)') 'Number of root(s) required',Problem%nStates
  write(Lu,'(6X,A)') 'Reference determinants'
  do i=1,nref_dice
    write(Lu,'(8X,A)') trim(diceocc(i))
  end do
  write(Lu,*)
  unused_var(this)
end subroutine Dice_Print_Settings

end module Dice_Solver
