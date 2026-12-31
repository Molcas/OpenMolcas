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

function niPre(kS)

use Symmetry_Info, only: Mul
use Orbital_Spaces, only: nSym
use input_mclr, only: nOrb
use MCLR_RAS, only: nAct_Types, Num_Orb_Type, Orb_Inact
use Definitions, only: iwp

implicit none
integer(kind=iwp) :: niPre
integer(kind=iwp), intent(in) :: kS
integer(kind=iwp) :: iS, iT, jS

niPre = 0
do iS=1,nSym
  jS = Mul(iS,kS)
  do iT=Orb_Inact,nAct_Types
    niPre = niPre+Num_Orb_Type(iS,iT)*(nOrb(jS)-Num_Orb_Type(jS,iT))
  end do
end do

end function niPre
