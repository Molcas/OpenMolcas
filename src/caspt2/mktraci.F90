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

subroutine mkTraCI(nTORB,TORB,STSYM,nConf,CI)

use Orbital_Spaces, only: NASH
use caspt2_module, only: nAES, nAPart, nAPOrb, nIsh, nSsh, nSym
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: nTORB, STSYM, nCONF
real(kind=wp), intent(inout) :: TORB(nTORB), CI(nConf)
integer(kind=iwp) :: iSTART, ISYM, ITO, ITOEND, ITOSTA, K, NA, NI, NP, NS

ITOEND = 0
do ISYM=1,NSYM
  NI = NISH(ISYM)
  NA = NASH(ISYM)
  NS = NSSH(ISYM)
  ITOSTA = ITOEND+1
  ITOEND = ITOEND+NI**2+sum(NAPORB(1:NAPART,ISYM)**2)+NS**2

  ITO = ITOSTA+NI**2
  if (NA <= 0) cycle
  ! one transformation per active partition (RAS1, RAS2, RAS3 or the GAS spaces)
  ISTART = NAES(ISYM)+1
  do K=1,NAPART
    NP = NAPORB(K,ISYM)
    if (NP > 0) call TRACI_RPT2(ISTART,NP,TORB(ITO),STSYM,NCONF,CI)
    ITO = ITO+NP**2
    ISTART = ISTART+NP
  end do
end do

end subroutine mkTraCI
