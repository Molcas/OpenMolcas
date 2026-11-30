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
! Stand-in for block_load3pdm2f of the Block-DMRG interface, compiled when OpenMolcas is
! configured without BLOCK. Same argument list as the real routine; it
! stops with a message if it is ever called.

#include "macros.fh"

subroutine block_load3pdm2f(N,P,iRoot,jRoot,iY,iZ)
use DMRG_Backends, only: Backend_Not_Available
use Constants, only: Zero
use Definitions, only: wp, iwp
implicit none
integer(kind=iwp), intent(in) :: N, iRoot, jRoot, iY, iZ
real(kind=wp), intent(out) :: P(*)
call Backend_Not_Available('Block','block_load3pdm2f')
P(1) = Zero
unused_var(N)
unused_var(iRoot)
unused_var(jRoot)
unused_var(iY)
unused_var(iZ)
end subroutine block_load3pdm2f
