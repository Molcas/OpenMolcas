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
use Constants, only: One
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: NOSQT, NBSQT
real(kind=wp), intent(in) :: DPT2_ori(NOSQT)
real(kind=wp), intent(inout) :: DPT2(NBSQT)
integer(kind=iwp) :: iMO, iSQ, iSym, nBasI, nFroI, nOrbI

iMO = 1
iSQ = 1
do iSym=1,nSym
  nOrbI = nOrb(iSym)
  nBasI = nBas(iSym)
  if (nOrbI > 0) then
    nFroI = nFro(iSym)
    !! Do for all orbitals
    call dgeAcc(One,DPT2_ori(iMO),nOrbI,'N',DPT2(iSQ+nFroI*(nBasI+1)),nBasI,nOrbI,nOrbI)
  end if
  iMO = iMO+nOrbI*nOrbI
  iSQ = iSQ+nBasI*nBasI
end do

end subroutine OLagFro0
