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
! Copyright (C) 2021, Yoshio Nishimoto                                 *
!***********************************************************************

subroutine PCG_RES(ICONV)
! Solve the lambda equation of the analytic gradients, (H0-E0) lambda = -RHS, with the vectors set up by
! CASPT2_Res (iRHS, iVecX, iVecR renamed there). The solver is the same as for the amplitude equation; with the
! keyword SCHUr case H is eliminated exactly by the Schur complement, otherwise the full system is iterated.
! ICONV  out  0 if converged, 16 if not converged in MaxIt iterations

use INPUTDATA, only: Input
use CASPT2_PCG, only: PCG_Iterate
use caspt2_global, only: iPrGlb
use PrintLevel, only: TERSE
use Definitions, only: iwp, u6

implicit none
integer(kind=iwp), intent(out) :: ICONV

call PCG_Iterate(Input%Schur,.true.,ICONV)

if (iPrGlb >= TERSE) then
  write(u6,'(A)') repeat('-',125)
  write(u6,*)
end if

end subroutine PCG_RES
