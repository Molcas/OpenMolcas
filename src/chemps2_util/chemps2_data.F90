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
! Data of the CheMPS2 interface, set by CheMPS2_Solver from the
! AS_Problem_t it is given (see as_solver_util). The routines of this
! directory use these instead of the modules of the MCSCF program.

module CheMPS2_Data

use Definitions, only: wp, iwp

implicit none
private

! Active space and macro iteration
integer(kind=iwp) :: iCIonly = 0, iOrbTyp = 0, ISPIN = 1, ITER = 0, lroots = 1, NAC = 0, NACPAR = 0, NACPR2 = 0, NACTEL = 0, &
                     NASH(8) = 0, NSYM = 1, STSYM = 1
real(kind=wp) :: CBLBM = 0.0_wp, THRE = 1.0e-8_wp
integer(kind=iwp), allocatable :: hfocc(:)
real(kind=wp), allocatable :: Energy(:)
! Options
integer(kind=iwp) :: chemps2_lrestart = 0, max_canonical = 40, max_sweep = 8, MxDMRG = 0
real(kind=wp) :: chemps2_blb = 0.5e-2_wp, chemps2_noise = 0.05_wp, davidson_tol = 1.0e-7_wp
logical(kind=iwp) :: chemps2_can = .true., chemps2_no4rdm = .false., chemps2_restart = .false., Do3RDM = .false.

public :: CBLBM, chemps2_blb, chemps2_can, chemps2_lrestart, chemps2_no4rdm, chemps2_noise, chemps2_restart, davidson_tol, &
          Do3RDM, Energy, hfocc, iCIonly, iOrbTyp, ISPIN, ITER, lroots, max_canonical, max_sweep, MxDMRG, NAC, NACPAR, NACPR2, &
          NACTEL, NASH, NSYM, STSYM, THRE

end module CheMPS2_Data
