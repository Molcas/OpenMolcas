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
! Stand-in for BlockCtl of the Block-DMRG interface, compiled when OpenMolcas is
! configured without BLOCK. Same argument list as the real routine; it
! stops with a message if it is ever called.

#include "macros.fh"

subroutine BlockCtl(LW1,TUVX,IFINAL,IRST)
use DMRG_Backends, only: Backend_Not_Available
use Definitions, only: wp, iwp
implicit none
real(kind=wp), intent(inout) :: LW1(*), TUVX(*)
integer(kind=iwp), intent(in) :: IFINAL, IRST
call Backend_Not_Available('Block','BlockCtl')
unused_var(LW1(1))
unused_var(TUVX(1))
unused_var(IFINAL)
unused_var(IRST)
end subroutine BlockCtl
