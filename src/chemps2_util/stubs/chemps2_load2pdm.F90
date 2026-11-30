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
! Stand-in for chemps2_load2pdm of the CheMPS2-DMRG interface, compiled when OpenMolcas is
! configured without CHEMPS2. Same argument list as the real routine; it
! stops with a message if it is ever called.

#include "macros.fh"

subroutine chemps2_load2pdm(NAC,PT,CHEMROOT,TRANS)
use DMRG_Backends, only: Backend_Not_Available
use Constants, only: Zero
use Definitions, only: wp, iwp
implicit none
integer(kind=iwp), intent(in) :: NAC, CHEMROOT
real(kind=wp), intent(out) :: PT(*)
logical(kind=iwp), intent(in) :: TRANS
call Backend_Not_Available('CheMPS2','chemps2_load2pdm')
PT(1) = Zero
unused_var(NAC)
unused_var(CHEMROOT)
unused_var(TRANS)
end subroutine chemps2_load2pdm
