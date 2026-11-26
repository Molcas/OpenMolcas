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
!  Select_DMRG_Solver
!
!> @brief
!>   Decide which external DMRG/SHCI back-end this RASSCF run uses.
!>
!> @details
!> Any combination of QCMaquis, Block, CheMPS2 and Dice may be compiled
!> in (see module DMRG_Backends). The back-end is chosen, in this order,
!> by
!>   1. the DICE keyword (Dice-SHCI),
!>   2. the DMSOlver keyword (\p User_Choice),
!>   3. an earlier choice in as_solver (the ACTIve keyword of DMRGSCF),
!>   4. the only DMRG back-end compiled in, if there is exactly one.
!> If DMRG was requested and none of these decides, the input is
!> rejected. The result is stored in as_solver ('qcmaquis', 'block',
!> 'chemps2', 'dice' or blank).
!>
!> @param[in]  DMRG_Requested  The DMRG keyword was given (or DMRGSCF asked for DMRG)
!> @param[in]  FCIDump_Only    DMRG was only switched on internally by FCIDUMP
!> @param[in]  Dice_Requested  The DICE keyword was given
!> @param[in]  User_Choice     Value of the DMSOlver keyword, blank if not given
!> @param[out] iRc             0 on success, 1 on an input error (message printed)
!***********************************************************************

subroutine Select_DMRG_Solver(DMRG_Requested,FCIDump_Only,Dice_Requested,User_Choice,iRc)

use active_space_solver_cfg, only: as_solver
use DMRG_Backends, only: Block_Available, CheMPS2_Available, Dice_Available, Number_Of_DMRG_Backends, QCMaquis_Available
use Definitions, only: iwp, u6

implicit none
logical(kind=iwp), intent(in) :: DMRG_Requested, FCIDump_Only, Dice_Requested
character(len=*), intent(in) :: User_Choice
integer(kind=iwp), intent(out) :: iRc
character(len=8) :: Choice

iRc = 0

if (Dice_Requested) then
  if (.not. Dice_Available) then
    call Refuse('DICE requested, but OpenMolcas was configured without the Dice interface (DICE=OFF).')
    return
  end if
  as_solver = 'dice'
  return
end if

Choice = adjustl(User_Choice)
call LoCase(Choice)
if (Choice == '') Choice = as_solver

if (Choice /= '') then
  select case (Choice)
    case ('qcmaquis')
      if (.not. QCMaquis_Available) call Refuse('QCMaquis requested, but OpenMolcas was configured without it (DMRG=OFF).')
    case ('block')
      if (.not. Block_Available) call Refuse('Block requested, but OpenMolcas was configured without it (BLOCK=OFF).')
    case ('chemps2')
      if (.not. CheMPS2_Available) call Refuse('CheMPS2 requested, but OpenMolcas was configured without it (CHEMPS2=OFF).')
    case default
      call Refuse('Unknown DMRG solver "'//trim(Choice)//'"; use QCMaquis, Block or CheMPS2.')
  end select
  if (iRc /= 0) return
  as_solver = Choice
  return
end if

! Nothing chosen explicitly
as_solver = ''
if (.not. DMRG_Requested) return

if (FCIDump_Only) then
  ! FCIDUMP switches DMRG on internally; only QCMaquis acts on that
  if (QCMaquis_Available) as_solver = 'qcmaquis'
  return
end if

select case (Number_Of_DMRG_Backends())
  case (0)
    call Refuse('DMRG requested, but OpenMolcas was configured without any DMRG interface (DMRG, BLOCK or CHEMPS2).')
  case (1)
    if (QCMaquis_Available) as_solver = 'qcmaquis'
    if (Block_Available) as_solver = 'block'
    if (CheMPS2_Available) as_solver = 'chemps2'
  case default
    call Refuse('Several DMRG interfaces are compiled in; choose one with DMSOlver = QCMaquis, Block or CheMPS2.')
end select

contains

subroutine Refuse(Message)
  character(len=*), intent(in) :: Message
  call WarningMessage(2,'Error in input processing.')
  write(u6,'(1X,A)') 'SELECT_DMRG_SOLVER: '//Message
  iRc = 1
end subroutine Refuse

end subroutine Select_DMRG_Solver
