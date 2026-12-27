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

subroutine RHS_Slot_IO( &
#                      define _CALLING_
#                      include "rhs_slot_io_interface.fh"
                      )
! Write (iOpt = 1) or read (iOpt = 2) the first N reals of the slot of block (iSym,iCase) of RHS vector iVec, i.e. of
! file LURHS(iVec) from disk address IOFFRHS(iSym,iCase) (set by RHS_INIT). Every transfer of RHS vector data between
! memory and LURHS goes through this routine. In parallel runs each process has its own file, and a slot holds the
! columns of the block that the process owns (RHS_DISTRIBUTION); N is then the size of the local part. Slots of vectors in
! the store (keyword VECMem, VecStore_Mod) are kept in memory instead.

use caspt2_global, only: LURHS
use caspt2_module, only: IOFFRHS
use VecStore_Mod, only: VecStore_Has, VecStore_IO
use Definitions, only: wp, iwp

implicit none
#include "rhs_slot_io_interface.fh"
integer(kind=iwp) :: iDisk

if (VecStore_Has(iVec,iCase)) then
  call VecStore_IO(iVec,iOpt,Buf,N,iSym,iCase)
else
  iDisk = IOFFRHS(iSym,iCase)
  call DDAFILE(LURHS(iVec),iOpt,Buf,N,iDisk)
end if

end subroutine RHS_Slot_IO
