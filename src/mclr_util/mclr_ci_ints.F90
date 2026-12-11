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

!> The one-body integrals of MCLR as TU of CI_Lib_Sigma: Int1 over all
!> orbitals in square symmetry blocks (block (iS,Mul(iS,iOp)), nOrb(iS) x
!> nOrb(Mul(iS,iOp)), column-major, in the order of iS), of which only the
!> active part enters; for Square the full square matrix
!> TU((u-1)*nAct+t), otherwise the triangle TU(iTri(t,u)) from the
!> elements t >= u. Zero outside the operator symmetry iOp.

subroutine MCLR_CI_Ints(iOp,Square,nInt1,Int1,nTU,TU)

use Symmetry_Info, only: Mul
use Orbital_Spaces, only: nAsh, nIsh, nOrb, nSym
use Index_Functions, only: iTri, nTri_Elem
use Constants, only: Zero
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: iOp, nInt1, nTU
logical(kind=iwp), intent(in) :: Square
real(kind=wp), intent(in) :: Int1(nInt1)
real(kind=wp), intent(out) :: TU(nTU)
integer(kind=iwp) :: iOff(8), iS, it, iu, jS, nA, nAOff(8), t, u

iOff(:) = 0
nAOff(:) = 0
nA = 0
do iS=1,nSym
  if (iS > 1) iOff(iS) = iOff(iS-1)+nOrb(iS-1)*nOrb(Mul(iS-1,iOp))
  nAOff(iS) = nA
  nA = nA+nAsh(iS)
end do
if (iOff(nSym)+nOrb(nSym)*nOrb(Mul(nSym,iOp)) > nInt1) call Abend()
if (Square) then
  if (nTU < nA**2) call Abend()
else
  if (nTU < nTri_Elem(nA)) call Abend()
end if
TU(:) = Zero
do iS=1,nSym
  jS = Mul(iS,iOp)
  do iu=1,nAsh(jS)
    u = nAOff(jS)+iu
    do it=1,nAsh(iS)
      t = nAOff(iS)+it
      if (Square) then
        TU((u-1)*nA+t) = Int1(iOff(iS)+(nIsh(jS)+iu-1)*nOrb(iS)+nIsh(iS)+it)
      else if (t >= u) then
        TU(iTri(t,u)) = Int1(iOff(iS)+(nIsh(jS)+iu-1)*nOrb(iS)+nIsh(iS)+it)
      end if
    end do
  end do
end do

end subroutine MCLR_CI_Ints
