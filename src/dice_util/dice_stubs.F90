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
! Stand-ins for the Dice-SHCI interface, compiled when OpenMolcas is
! configured without DICE. They keep the same argument lists as the real
! routines and stop with a message if they are ever called.

#include "macros.fh"

subroutine DiceCtl(W1,TUVX,IFINAL,IRST)
use DMRG_Backends, only: Backend_Not_Available
use Definitions, only: wp, iwp
implicit none
real(kind=wp), intent(in) :: W1(*), TUVX(*)
integer(kind=iwp), intent(in) :: IFINAL, IRST
call Backend_Not_Available('Dice','DiceCtl')
unused_var(W1(1))
unused_var(TUVX(1))
unused_var(IFINAL)
unused_var(IRST)
end subroutine DiceCtl

subroutine DICE_DENSI_RASSCF(jRoot,D,DS,PS,PA,PT)
use DMRG_Backends, only: Backend_Not_Available
use Constants, only: Zero
use Definitions, only: wp, iwp
implicit none
integer(kind=iwp), intent(in) :: jRoot
real(kind=wp), intent(out) :: D(*), DS(*), PS(*), PA(*), PT(*)
call Backend_Not_Available('Dice','DICE_DENSI_RASSCF')
D(1) = Zero
DS(1) = Zero
PS(1) = Zero
PA(1) = Zero
PT(1) = Zero
unused_var(jRoot)
end subroutine DICE_DENSI_RASSCF

subroutine molcas2dice(str)
use DMRG_Backends, only: Backend_Not_Available
implicit none
character(len=500), intent(inout) :: str
call Backend_Not_Available('Dice','molcas2dice')
unused_var(str)
end subroutine molcas2dice
