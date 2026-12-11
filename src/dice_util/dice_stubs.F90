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

#include "compiler_features.h"
#ifndef _ENABLE_DICE_SHCI_

#include "macros.fh"

!> Dice interface without Dice (DICE=OFF): stand-ins that stop with a message
module Dice_Interface

use DMRG_Backends, only: Backend_Not_Available
use Definitions, only: wp, iwp

implicit none
private

public :: DICE_DENSI_RASSCF, DiceCtl, molcas2dice

contains

! Stand-in for DiceCtl of the Dice-SHCI interface, compiled when OpenMolcas is
! configured without DICE. Same argument list as the real routine; it
! stops with a message if it is ever called.

subroutine DiceCtl(W1,TUVX,IFINAL,IRST)
  real(kind=wp), intent(in) :: W1(*), TUVX(*)
  integer(kind=iwp), intent(in) :: IFINAL, IRST
  call Backend_Not_Available('Dice','DiceCtl')
  unused_var(W1(1))
  unused_var(TUVX(1))
  unused_var(IFINAL)
  unused_var(IRST)
end subroutine DiceCtl

! Stand-in for DICE_DENSI_RASSCF of the Dice-SHCI interface, compiled when OpenMolcas is
! configured without DICE. Same argument list as the real routine; it
! stops with a message if it is ever called.

subroutine DICE_DENSI_RASSCF(jRoot,D,DS,PS,PA,PT)
  use Constants, only: Zero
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

! Stand-in for molcas2dice of the Dice-SHCI interface, compiled when OpenMolcas is
! configured without DICE. Same argument list as the real routine; it
! stops with a message if it is ever called.

subroutine molcas2dice(str)
  character(len=500), intent(inout) :: str
  call Backend_Not_Available('Dice','molcas2dice')
  unused_var(str)
end subroutine molcas2dice

end module Dice_Interface

#elif ! defined (EMPTY_FILES)

! Some compilers do not like empty files
#include "macros.fh"
dummy_empty_procedure(Dice_Stubs)

#endif
