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
! Copyright (C) 2021, Yoshio Nishimoto                                 *
!***********************************************************************

subroutine OLagFro0(NOSQT,NBSQT,DPT2_ori,DPT2)

use caspt2_module, only: NBAS, NFRO, NORB, NSYM
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: NOSQT, NBSQT
real(kind=wp), intent(in) :: DPT2_ori(NOSQT)
real(kind=wp), intent(inout) :: DPT2(NBSQT)
integer(kind=iwp) :: iMO, iOrb, iSQ, iSym, jOrb, nBasI, nFroI, nOrbI

iMO = 1
iSQ = 1
do iSym=1,nSym
  nOrbI = nOrb(iSym)
  nBasI = nBas(iSym)
  if (nOrbI > 0) then
    nFroI = nFro(iSym)
    !! Do for all orbitals
    do iOrb=1,nOrbI
      do jOrb=1,nOrbI
        DPT2(iSQ+nFroI+iOrb-1+nBasI*(nFroI+jOrb-1)) = DPT2_ori(iMO+iOrb-1+nOrbI*(jOrb-1))
        DPT2(iSQ+nFroI+jOrb-1+nBasI*(nFroI+iOrb-1)) = DPT2_ori(iMO+jOrb-1+nOrbI*(iOrb-1))
      end do
    end do
  end if
  iMO = iMO+nOrbI*nOrbI
  iSQ = iSQ+nBasI*nBasI
end do

end subroutine OLagFro0
