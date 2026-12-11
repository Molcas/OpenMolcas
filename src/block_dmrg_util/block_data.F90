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
! Data of the Block-DMRG interface, set by Block_Solver from the
! AS_Problem_t it is given (see as_solver_util). The routines of this
! directory use these instead of the modules of the MCSCF program.

module Block_Data

use Constants, only: Zero
use Definitions, only: wp, iwp

implicit none
private

integer(kind=iwp) :: iOrbTyp = 0, ISPIN = 1, lRoots = 1, MxDMRG = 0, NAC = 0, NACPAR = 0, NACPR2 = 0, NACTEL = 0, NASH(8) = 0, &
                     NRS2T = 0, NSYM = 1, STSYM = 1
real(kind=wp) :: ROTMAX = Zero, THRE = 1.0e-8_wp
logical(kind=iwp) :: Do3RDM = .false.
integer(kind=iwp), allocatable :: HFOCC(:)
real(kind=wp), allocatable :: Energy(:)

public :: Do3RDM, Energy, HFOCC, iOrbTyp, ISPIN, lRoots, MxDMRG, NAC, NACPAR, NACPR2, NACTEL, NASH, NRS2T, NSYM, ROTMAX, STSYM, THRE

end module Block_Data
