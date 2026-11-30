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
! Stand-in for molcas2dice of the Dice-SHCI interface, compiled when OpenMolcas is
! configured without DICE. Same argument list as the real routine; it
! stops with a message if it is ever called.

#include "macros.fh"

subroutine molcas2dice(str)
use DMRG_Backends, only: Backend_Not_Available
implicit none
character(len=500), intent(inout) :: str
call Backend_Not_Available('Dice','molcas2dice')
unused_var(str)
end subroutine molcas2dice
