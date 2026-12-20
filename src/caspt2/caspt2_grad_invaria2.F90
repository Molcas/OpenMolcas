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

subroutine caspt2_grad_invaria2(NDPT2,nOLag,DPT2,OLag)
! Compute pseudo-density in the inactive and secondary orbital blocks for MRPT2 methods that are not invariant with respect to
! orbital rotations among inactive and secondary orbitals using the canonical condition of MOs
! See the IPEA-shift implementation for the active block non-invariance, and the sigma^P implementation for the non-invariance
! with respect to rotations in the internally contracted basis

use Orbital_Spaces, only: nAsh
use caspt2_module, only: EPSE, EPSI, nBas, nFro, nIsh, nSsh, nSym
use Constants, only: Half
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: NDPT2, nOLag
real(kind=wp), intent(inout) :: DPT2(NDPT2)
real(kind=wp), intent(in) :: OLag(nOLag)
integer(kind=iwp) :: iMO, iOrb, iSym, jOrb, nAshI, nBasI, nFroI, nIshI, nSshI
real(kind=wp) :: Tmp

iMO = 1
do iSym=1,nSym
  nBasI = nBas(iSym)
  nFroI = nFro(iSym)
  nIshI = nIsh(iSym)
  if (nIshI > 0) then
    do iOrb=nFroI+1,nFroI+nIshI
      do jOrb=iOrb+1,nFroI+nIshI
        Tmp = -Half*(OLag(iMO+iOrb-1+nBasI*(jOrb-1))-OLag(iMO+jOrb-1+nBasI*(iOrb-1)))/(EPSI(iOrb-nFroI)-EPSI(jOrb-nFroI))
        DPT2(iMO+iOrb-1+nBasI*(jOrb-1)) = Tmp
        DPT2(iMO+jOrb-1+nBasI*(iOrb-1)) = Tmp
      end do
    end do
  end if
  nSshI = nSsh(iSym)
  nAshI = nAsh(iSym)
  if (nSshI > 0) then
    do iOrb=nFroI+nIshI+nAshI+1,nFroI+nIshI+nAshI+nSshI
      do jOrb=iOrb+1,nFroI+nIshI+nAshI+nSshI
        Tmp = -Half*(OLag(iMO+iOrb-1+nBasI*(jOrb-1))-OLag(iMO+jOrb-1+nBasI*(iOrb-1)))/ &
              (EPSE(iOrb-nFroI-nIshI-nAshI)-EPSE(jOrb-nFroI-nIshI-nAshI))
        DPT2(iMO+iOrb-1+nBasI*(jOrb-1)) = Tmp
        DPT2(iMO+jOrb-1+nBasI*(iOrb-1)) = Tmp
      end do
    end do
  end if
  iMO = iMO+nBasI*nBasI
end do

end subroutine caspt2_grad_invaria2
