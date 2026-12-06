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

subroutine AddDEPSA(nDPT2,nAshT,DPT2,DEPSA)

use Orbital_Spaces, only: NASH
use caspt2_module, only: NAES, NBAS, NFRO, NISH, NSYM
use Constants, only: Half
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: nDPT2, nAshT
real(kind=wp), intent(inout) :: DPT2(nDPT2)
real(kind=wp), intent(in) :: DEPSA(nAshT,nAshT)
integer(kind=iwp) :: iMO, iOrb, iOrb0, iSym, itabs, iuabs, jOrb, jOrb0, nBasI
real(kind=wp) :: Val

iMO = 1
do iSym=1,nSym
  nBasI = nBas(iSym)
  if (nBasI > 0) then
    !! Add active orbital density
    !! Probably incorrect if symmetry
    do iOrb0=1,nAsh(iSym)
      iOrb = nFro(iSym)+nIsh(iSym)+iOrb0
      itabs = iOrb0+NAES(iSym)
      do jOrb0=1,nAsh(iSym)
        jOrb = nFro(iSym)+nIsh(iSym)+jOrb0
        iuabs = jOrb0+NAES(iSym)
        DPT2(iMO+iOrb-1+nBasI*(jOrb-1)) = DPT2(iMO+iOrb-1+nBasI*(jOrb-1))+DEPSA(itabs,iuabs)
      end do
    end do
    !! Symmetrize DPT2 (for shift)
    do iOrb=1,nBasI
      do jOrb=1,iOrb-1
        Val = (DPT2(iMO+iOrb-1+nBasI*(jOrb-1))+DPT2(iMO+jOrb-1+nBasI*(iOrb-1)))*Half
        DPT2(iMO+iOrb-1+nBasI*(jOrb-1)) = Val
        DPT2(iMO+jOrb-1+nBasI*(iOrb-1)) = Val
      end do
    end do
  end if
  iMO = iMO+nBasI*nBasI
end do

end subroutine AddDEPSA
