!***********************************************************************
! This file is part of OpenMolcas.                                     *
!                                                                      *
! OpenMolcas is free software; you can redistribute it and/or modify   *
! it under the terms of the GNU Lesser General Public License, v. 2.1. *
! OpenMolcas is distributed in the hope that it will be useful, but it *
! is provided "as is" and without any express or implied warranties.   *
! For more details see the full text of the license in the file        *
! LICENSE or in <http://www.gnu.org/licenses/>.                        *
!***********************************************************************
!                                                                      *
! Copyright (C) 2026, Roland Lindh                                     *
!***********************************************************************

subroutine Step_Check(Failed)
!***********************************************************************
!                                                                      *
!     Object: To stop all processes if one could not compute its step. *
!                                                                      *
!     Each process computes the step itself. One that stopped alone    *
!     would leave the others waiting in the next communication. Each   *
!     process has to call this routine once for each step: with        *
!     Failed = .true. where it can not go on, else when it has the     *
!     step.                                                            *
!                                                                      *
!     Failed : this process has no step                                *
!                                                                      *
!***********************************************************************

use Definitions, only: iwp

implicit none
logical(kind=iwp), intent(in) :: Failed
integer(kind=iwp) :: nFailed

nFailed = merge(1,0,Failed)
call GAIGOP_SCAL(nFailed,'max')
if (nFailed > 0) call Quit_OnConvError()

end subroutine Step_Check
