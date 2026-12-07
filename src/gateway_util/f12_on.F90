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

! F12_On: .true. if the basis set information (RunFile, written by
! GATEWAY) contains an F12 auxiliary basis (keywords F12 or ABSB), i.e.
! if F12 corrections are requested for the subsequent correlated energy
! calculations. Modules without F12 gradients use it to abort.
function F12_On()

! reads the ABS dimensions (nBas_ABS, last column of the basis dump 'iDmp')
! directly from the RunFile; no basis set data are loaded

use Basis_Info, only: nFields
use stdalloc, only: mma_allocate, mma_deallocate
use Definitions, only: iwp

implicit none
logical(kind=iwp) :: F12_On
integer(kind=iwp) :: iOff, Len1, Len2
logical(kind=iwp) :: Found
integer(kind=iwp), allocatable :: iDmp(:)

F12_On = .false.
call qpg_iArray('iDmp',Found,Len1)
if ((.not. Found) .or. (Len1 < nFields)) return
call mma_allocate(iDmp,Len1,label='iDmp')
call Get_iArray('iDmp',iDmp,Len1)
Len2 = Len1/nFields
iOff = (Len2-1)*nFields
F12_On = sum(iDmp(iOff+31:iOff+38)) > 0
call mma_deallocate(iDmp)

end function F12_On
