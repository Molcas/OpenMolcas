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
! Data of the Dice-SHCI interface, set by Dice_Solver from the
! AS_Problem_t it is given (see as_solver_util). The routines of this
! directory use these instead of the modules of the MCSCF program.

module Dice_Data

use Definitions, only: wp, iwp

implicit none
private

! Active space and macro iteration
integer(kind=iwp) :: ISPIN = 1, ITER = 0, lroots = 1, NAC = 0, NACPAR = 0, NACPR2 = 0, NACTEL = 0, NASH(8) = 0, NSYM = 1, STSYM = 1
real(kind=wp), allocatable :: Energy(:)
! Options
integer(kind=iwp) :: dice_iter = 20, dice_sampleN = 200, nref_dice = 0
real(kind=wp) :: dice_eps1 = 1.0e-4_wp, dice_eps2 = 1.0e-5_wp
logical(kind=iwp) :: dice_restart = .false., dice_stoc = .false.
character(len=500) :: diceocc(20) = ''

public :: dice_eps1, dice_eps2, dice_iter, dice_restart, dice_sampleN, dice_stoc, diceocc, Energy, ISPIN, ITER, lroots, NAC, &
          NACPAR, NACPR2, NACTEL, NASH, nref_dice, NSYM, STSYM

end module Dice_Data
