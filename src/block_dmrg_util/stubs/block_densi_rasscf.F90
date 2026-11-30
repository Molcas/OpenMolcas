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
! Stand-in for BLOCK_DENSI_RASSCF of the Block-DMRG interface, compiled when OpenMolcas is
! configured without BLOCK. Same argument list as the real routine; it
! stops with a message if it is ever called.

#include "macros.fh"

subroutine BLOCK_DENSI_RASSCF(jRoot,D,DS,PS,PA,PT)
use DMRG_Backends, only: Backend_Not_Available
use Constants, only: Zero
use Definitions, only: wp, iwp
implicit none
integer(kind=iwp), intent(inout) :: jRoot
real(kind=wp), intent(out) :: D(*), DS(*), PS(*), PA(*)
real(kind=wp), intent(inout) :: PT(*)
call Backend_Not_Available('Block','BLOCK_DENSI_RASSCF')
D(1) = Zero
DS(1) = Zero
PS(1) = Zero
PA(1) = Zero
unused_var(jRoot)
unused_var(PT(1))
end subroutine BLOCK_DENSI_RASSCF
