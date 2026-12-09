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

subroutine Ci_Ci(ipcid,ips2)

use CI_Lib_Info, only: CI_Lib_Space
use ipPage, only: ipin, W
use MCLR_Data, only: FIMO, INT2
use MCLR_procedures, only: CISigma_sa
use input_mclr, only: ERASSCF, NCSF, nRoots, PotNuc, rIn_Ene, Weight
use Constants, only: Two
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: ipCID, ipS2
integer(kind=iwp) :: i, n
real(kind=wp) :: EC, rDum(1)
integer(kind=iwp), parameter :: iState = 1

call CISigma_sa(0,CI_Lib_Space(iState)%STSym,CI_Lib_Space(iState)%STSym,FIMO,size(FIMO,kind=iwp),Int2,size(Int2,kind=iwp),rDum,1, &
                ipCId,ips2,.true.)
call ipin(ipCId)
call ipin(ipS2)
n = ncsf(CI_Lib_Space(iState)%STSym)
do i=1,nroots
  EC = (rin_ene+potnuc-ERASSCF(i))*Weight(i)
  W(ipS2)%A((i-1)*n+1:i*n) = W(ipS2)%A((i-1)*n+1:i*n)+EC*W(ipCId)%A((i-1)*n+1:i*n)
end do
W(ipS2)%A(1:nroots*ncsf(CI_Lib_Space(iState)%STSym)) = Two*W(ipS2)%A(1:nroots*ncsf(CI_Lib_Space(iState)%STSym))

end subroutine Ci_Ci
