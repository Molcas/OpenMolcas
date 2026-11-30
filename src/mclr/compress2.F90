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

subroutine Compress2(ArrayIn,ArrayOut,dsym)
!************************************************************
!
!     Change from kappa   to vector notation
!                      ip
!
!     where i is occupied and p is general
!
!     used by the preconditioner.
!
!************************************************************

use Symmetry_Info, only: Mul
use MCLR_Data, only: ipMat, nB, nDens, nDensC
use Orbital_Spaces, only: nIsh, nSym
use CI_Input, only: nRs1, nRs2, nRs3
use MCLR_RAS, only: Orb_Inact, Orb_RAS1, Orb_RAS2, Orb_RAS3, Orb_Type
use input_mclr, only: nOrb, TimeDep
use Constants, only: Zero, One
use Definitions, only: wp, iwp

implicit none
real(kind=wp), intent(in) :: ArrayIn(nDens)
real(kind=wp), intent(out) :: ArrayOut(nDensC)
integer(kind=iwp), intent(inout) :: dsym
integer(kind=iwp) :: i1, iBas, ij, Index1, IndexC, iSym, iT, jBas, jSym, jT
real(kind=wp) :: Fact

!                                                                      *
!***********************************************************************
!                                                                      *

indexC = 0
jT = -1
i1 = 0
Fact = One
if (dsym < 0) Fact = -Fact
dsym = abs(dsym)
ArrayOut(:) = Zero

do iSym=1,nSym
  jSym = Mul(iSym,dSym)

  do jBas=1,nB(jSym)

    ! the type of jBas (an occupied orbital) and the number i1 of the
    ! orbitals of that type in iSym
    select case (Orb_Type(jSym,jBas))
      case (Orb_Inact)
        jT = Orb_Inact
        i1 = nIsh(isym)
      case (Orb_RAS1)
        jT = Orb_RAS1
        i1 = nRs1(isym)
      case (Orb_RAS2)
        jT = Orb_RAS2
        i1 = nRs2(isym)
      case (Orb_RAS3)
        jT = Orb_RAS3
        i1 = nRs3(isym)
    end select

    do iBas=1,nOrb(iSym)

      ! the rotations with orbitals of a higher type are shifted by i1
      ! (the secondary orbitals are always higher than jBas)
      iT = Orb_Type(iSym,iBas)
      ij = 0
      if (iT > jT) ij = i1
      !                                                                *
      !*****************************************************************
      !                                                                *
      if (Timedep) then
        if (iT /= jT) then
          indexC = indexc+1
          Index1 = ipMat(iSym,jSym)+(jBas-1)*nOrb(iSym)+iBas-1
          ArrayOut(Index1) = Fact*ArrayIn(indexC)
        end if
      else
        if (iT > jT) then
          indexC = indexc+1
          Index1 = ipMat(iSym,jSym)+(jBas-1)*nOrb(iSym)+iBas-ij-1
          ArrayOut(IndexC) = ArrayIn(index1)
          !Index2 = ipMat(jSym,iSym)+(iBas-1)*nOrb(jSym)+jBas-ji-1
          !if (jBas <= nB(jsym)) ArrayOut(Index2)=Fact*ArrayIn(indexC)
        end if
      end if
      !                                                                *
      !*****************************************************************
      !                                                                *
    end do  ! iBas
  end do    ! jBas
end do      ! iSym
!                                                                      *
!***********************************************************************
!                                                                      *

end subroutine Compress2
