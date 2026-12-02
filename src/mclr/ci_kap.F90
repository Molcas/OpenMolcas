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

subroutine CI_KAP(ipcid,fock,fockOut,isym)

use CI_Lib_Info, only: CI_Lib_Space
use ipPage, only: ipnout !, W
use MCLR_Data, only: ipCI, n2Dens, nDens
use input_mclr, only: ntAsh
use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Zero
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), parameter :: iState = 1
integer(kind=iwp), intent(in) :: ipCID, iSym
real(kind=wp), intent(out) :: Fock(nDens), FockOut(nDens)
real(kind=wp) :: D0
real(kind=wp), allocatable :: De(:), Pe(:)

call ipnout(-1)
call mma_allocate(De,ntash**2,Label='De')
call mma_allocate(Pe,n2Dens,Label='Pe')

call CIDens_SA(.true.,ipCI,ipCid,CI_Lib_Space(iState)%STSym,CI_Lib_Space(iState)%STSym,Pe,De)

d0 = Zero
call FockGen(d0,De,Pe,Fock,FockOut,isym)
call mma_deallocate(De)
call mma_deallocate(Pe)

end subroutine CI_KAP
