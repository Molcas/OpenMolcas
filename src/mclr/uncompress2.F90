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
! Copyright (C) 1997, Anders Bernhardsson                              *
!***********************************************************************

subroutine UnCompress2(ArrayIn,ArrayOut,dsym)
!************************************************************
!
! Change from vector to kappa   notation
!                            ip
!
! where i is occupied and p is general
!
! used by the preconditioner.
!
!************************************************************

use Symmetry_Info, only: Mul
use MCLR_Data, only: ipMat, nB, nDens, nDensC
use Orbital_Spaces, only: nIsh, nSym
use CI_Input, only: nRS1, nRS2, nRS3
use MCLR_RAS, only: Orb_Inact, Orb_RAS1, Orb_RAS2, Orb_RAS3, Orb_Type
use input_mclr, only: nOrb, TimeDep
use Constants, only: Zero, One
use Definitions, only: wp, iwp

implicit none
real(kind=wp), intent(in) :: ArrayIn(nDensC)
real(kind=wp), intent(out) :: ArrayOut(nDens)
integer(kind=iwp), intent(inout) :: dsym
integer(kind=iwp) :: i1, iBas, ij, Index1, Index2, IndexC, iSym, iT, j1, jBas, ji, jSym, jT
real(kind=wp) :: Fact

indexC = 0
Fact = One
if (dsym < 0) Fact = -Fact
dsym = abs(dsym)
ArrayOut(:) = Zero
jT = 0 ! dummy initialize
i1 = 0 ! dummy initialize
j1 = 0 ! dummy initialize
do iSym=1,nSym
  do jSym=1,nSym
    if (Mul(iSym,jSym) == dSym) then
      do jBas=1,nB(jSym)
        ! the type of jBas (an occupied orbital) and the numbers i1, j1 of
        ! the orbitals of that type in iSym and jSym
        select case (Orb_Type(jSym,jBas))
          case (Orb_Inact)
            jT = Orb_Inact
            i1 = nIsh(isym)
            j1 = nIsh(jsym)
          case (Orb_RAS1)
            jT = Orb_RAS1
            i1 = nRs1(isym)
            j1 = nRs1(jsym)
          case (Orb_RAS2)
            jT = Orb_RAS2
            i1 = nRs2(isym)
            j1 = nRs2(jsym)
          case (Orb_RAS3)
            jT = Orb_RAS3
            i1 = nRs3(isym)
            j1 = nRs3(jsym)
        end select
        do iBas=1,nOrb(iSym)
          ! the rotations with orbitals of a higher type are shifted by i1,
          ! the others by j1 (the secondary orbitals are always higher)
          iT = Orb_Type(iSym,iBas)
          if (iT > jT) then
            ij = i1
            ji = 0
          else
            ij = 0
            ji = j1
          end if
          if (Timedep) then
            if (iT /= jT) then
              indexC = indexc+1
              Index1 = ipMat(iSym,jSym)+(jBas-1)*norb(iSym)+iBas-1
              ArrayOut(Index1) = Fact*ArrayIn(indexC)
            end if
          else
            if (iT > jT) then
              indexC = indexc+1
              Index1 = ipMat(iSym,jSym)+(jBas-1)*norb(iSym)+iBas-ij-1
              Index2 = ipMat(jSym,iSym)+(iBas-1)*norb(jSym)+jBas-ji-1
              ArrayOut(Index1) = Fact*ArrayIn(indexC)
              if (iBas <= nB(isym)) ArrayOut(Index2) = Fact*ArrayIn(indexC)
            end if
          end if
        end do
      end do
    end if
  end do
end do

end subroutine UnCompress2
