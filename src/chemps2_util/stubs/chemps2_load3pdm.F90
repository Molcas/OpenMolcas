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
! Stand-in for chemps2_load3pdm of the CheMPS2-DMRG interface, compiled when OpenMolcas is
! configured without CHEMPS2. Same argument list as the real routine; it
! stops with a message if it is ever called.

#include "macros.fh"

subroutine chemps2_load3pdm(NAC,idxG3,NG3,storage,doG3,EPSA,F2,chemroot,TRANS)
use DMRG_Backends, only: Backend_Not_Available
use Constants, only: Zero
use Definitions, only: wp, iwp, byte
implicit none
integer(kind=iwp), intent(in) :: NAC, NG3, chemroot
integer(kind=byte), intent(in) :: idxG3(6,*)
real(kind=wp), intent(inout) :: storage(*)
logical(kind=iwp), intent(in) :: doG3, TRANS
real(kind=wp), intent(in) :: EPSA(*)
real(kind=wp), intent(out) :: F2(*)
call Backend_Not_Available('CheMPS2','chemps2_load3pdm')
F2(1) = Zero
unused_var(NAC)
unused_var(idxG3(1,1))
unused_var(NG3)
unused_var(storage(1))
unused_var(doG3)
unused_var(EPSA(1))
unused_var(chemroot)
unused_var(TRANS)
end subroutine chemps2_load3pdm
