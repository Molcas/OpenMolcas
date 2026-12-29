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
! Copyright (C) 2014, Naoki Nakatani                                   *
!***********************************************************************

subroutine MKXMAT(TORB,XMAT)
! Make full transformation matrix for active space from the TOrb matrix
! for each symmetry.
! Written by N. Nakatani, Oct. 2014

use caspt2_global, only: NTORB
use Orbital_Spaces, only: NASH
use caspt2_module, only: nAES, nAPart, nAPOrb, nAshT, nIsh, nSsh, nSym
use Definitions, only: wp, iwp

implicit none
real(kind=wp), intent(in) :: TORB(NTORB)
real(kind=wp), intent(out) :: XMAT(NASHT,NASHT)
integer(kind=iwp) :: I, IP, ISTART, ISYM, ITO, ITOEND, ITOSTA, J, JP, K, NA, NI, NP, NS

if (NASHT > 0) then
  ITOEND = 0
  do ISYM=1,NSYM
    NI = NISH(ISYM)
    NA = NASH(ISYM)
    NS = NSSH(ISYM)
    ITOSTA = ITOEND+1
    ITOEND = ITOEND+NI**2+sum(NAPORB(1:NAPART,ISYM)**2)+NS**2

    ! Normally, only one active partition is non-empty for DMRG-CASSCF
    ITO = ITOSTA+NI**2
    if (NA > 0) then
      ! one block per active partition (RAS1, RAS2, RAS3 or the GAS spaces)
      ISTART = NAES(ISYM)
      do K=1,NAPART
        NP = NAPORB(K,ISYM)
        do JP=1,NP
          J = ISTART+JP
          do IP=1,NP
            I = ISTART+IP
            XMAT(I,J) = TORB(ITO)
            ITO = ITO+1
          end do
        end do
        ISTART = ISTART+NP
      end do
    end if
  end do
end if

end subroutine MKXMAT
