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
! Copyright (C) 1994, Per Ake Malmqvist                                *
!***********************************************************************
!--------------------------------------------*
! 1994  PER-AAKE MALMQUIST                   *
! DEPARTMENT OF THEORETICAL CHEMISTRY        *
! UNIVERSITY OF LUND                         *
! SWEDEN                                     *
!--------------------------------------------*

subroutine AddDPTC(nDPTC,nDSUM,DPTC,DSUM)

use caspt2_module, only: NBAS, NFRO, NORB, NSYM
use Constants, only: One, Half
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: nDPTC, nDSUM
real(kind=wp), intent(in) :: DPTC(nDPTC)
real(kind=wp), intent(inout), target :: DSUM(nDSUM)
integer(kind=iwp) :: iMO, iSQ, iSym, nBasI, nFroI, nOrbI
real(kind=wp), pointer :: DBlk(:,:)

iMO = 1
iSQ = 1
do iSym=1,nSym
  nOrbI = nOrb(iSym)
  nBasI = nBas(iSym)
  nFroI = nFro(iSym)
  if (nBasI > 0) then
    !! Add active orbital density
    !! Probably incorrect if symmetry
    DBlk(1:nOrbI,1:nOrbI) => DSUM(iMO:iMO+nOrbI**2-1)
    call dgeAcc(One,DPTC(iSQ+nFroI+nBasI*nFroI),nBasI,'N',DBlk,nOrbI,nOrbI,nOrbI)
    !! Symmetrize DSUM
    DBlk(:,:) = Half*(DBlk(:,:)+transpose(DBlk(:,:)))
  end if
  iMO = iMO+nOrbI*nOrbI
  iSQ = iSQ+nBasI*nBasI
end do
nullify(DBlk)

end subroutine AddDPTC
