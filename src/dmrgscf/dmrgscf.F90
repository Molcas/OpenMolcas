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
! Copyright (C) 2017, Stefan Knecht                                    *
!***********************************************************************

subroutine dmrgscf(iReturn)

use rasscf_global, only: doDMRG
use AS_Solver, only: AS_Input_Lines, AS_Input_Name
use Definitions, only: iwp

implicit none

integer(kind=iwp), intent(inout) :: iReturn
! ----------------------------------------------------------------------

!> set DMRG driver as active space solver
call set_as_solver()

!> read DMRG settings (driver-specific input)
call set_dmrg_settings()

!> call wave function optimizer
iReturn = 0
call rasscf(iReturn)

!> reset in case we call RASSCF (or RASSI or CASPT2) afterwards requesting a CI driver
doDMRG = .false.
AS_Input_Name = ''
if (allocated(AS_Input_Lines)) deallocate(AS_Input_Lines)

end subroutine dmrgscf
! ----------------------------------------------------------------------
