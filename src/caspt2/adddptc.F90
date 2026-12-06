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
use Constants, only: Half
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: nDPTC, nDSUM
real(kind=wp), intent(in) :: DPTC(nDPTC)
real(kind=wp), intent(inout) :: DSUM(nDSUM)
integer(kind=iwp) :: iMO, iOrb, iSQ, iSym, jOrb, nBasI, nFroI, nOrbI
real(kind=wp) :: Val

iMO = 1
iSQ = 1
do iSym=1,nSym
  nOrbI = nOrb(iSym)
  nBasI = nBas(iSym)
  nFroI = nFro(iSym)
  if (nBasI > 0) then
    !! Add active orbital density
    !! Probably incorrect if symmetry
    do iOrb=1,nOrbI
      do jOrb=1,nOrbI
        DSUM(iMO+iOrb-1+nOrbI*(jOrb-1)) = DSUM(iMO+iOrb-1+nOrbI*(jOrb-1))+DPTC(iSQ+nFroI+iOrb-1+nBasI*(nFroI+jOrb-1))
      end do
    end do
    !! Symmetrize DSUM
    do iOrb=1,nOrbI
      do jOrb=1,iOrb-1
        Val = (DSUM(iMO+iOrb-1+nOrbI*(jOrb-1))+DSUM(iMO+jOrb-1+nOrbI*(iOrb-1)))*Half
        DSUM(iMO+iOrb-1+nOrbI*(jOrb-1)) = Val
        DSUM(iMO+jOrb-1+nOrbI*(iOrb-1)) = Val
      end do
    end do
  end if
  iMO = iMO+nOrbI*nOrbI
  iSQ = iSQ+nBasI*nBasI
end do

end subroutine AddDPTC
