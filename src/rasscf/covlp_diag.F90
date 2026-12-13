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

subroutine COVLP_Diag(SD,DIA,nIAIA,PA,nPA,SXN,nSXS)
! Diagonal of the super-CI metric S of COVLP / COVLP_Apply: SD(k) = S(k,k), k = 1..NROOT+NSXS.

use Index_Functions, only: iTri
use rasscf_global, only: NROOT
use Orbital_Spaces, only: NASH, NISH, NSSH, NSYM
use Constants, only: One, Two, Four
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: nIAIA, nPA, NSXS
real(kind=wp), intent(out) :: SD(NROOT+NSXS)
real(kind=wp), intent(in) :: DIA(nIAIA), PA(nPA), SXN(NSXS)
integer(kind=iwp) :: IASHI, ISTBM, ISTIA, ISYM, K, NAE, NAO, NEO, NIA, NIO, NP, NR, NT, NTT, NTUT, NU, NUT

SD(1:NROOT) = One
SD(NROOT+1:NROOT+NSXS) = 1.0e-6_wp
ISTIA = 0
ISTBM = 0
IASHI = 0
do ISYM=1,NSYM
  NIO = NISH(ISYM)
  NAO = NASH(ISYM)
  NIA = NIO+NAO
  NEO = NSSH(ISYM)
  NAE = NAO+NEO
  ! secondary columns, all rows r: DIA(r,r)
  do NP=NAO+1,NAE
    do NR=1,NIA
      K = ISTBM+NIA*(NP-1)+NR
      SD(NROOT+K) = SD(NROOT+K)+SXN(K)**2*DIA(ISTIA+NIA*(NR-1)+NR)
    end do
  end do
  ! active columns p, inactive rows: 2 - D(p,p)
  do NP=1,NAO
    do NR=1,NIO
      K = ISTBM+NIA*(NP-1)+NR
      SD(NROOT+K) = SD(NROOT+K)+SXN(K)**2*(Two-DIA(ISTIA+NIA*(NIO+NP-1)+NIO+NP))
    end do
  end do
  ! active column t, active row u (t > u): -4 PA(tu,tu) + D(t,t) + D(u,u)
  do NT=2,NAO
    NTT = NT+IASHI
    do NU=1,NT-1
      NUT = NU+IASHI
      NTUT = iTri(NTT,NUT)
      K = ISTBM+NIA*(NT-1)+NIO+NU
      SD(NROOT+K) = SD(NROOT+K)+SXN(K)**2*(-Four*PA(iTri(NTUT,NTUT))+DIA(ISTIA+NIA*(NIO+NT-1)+NIO+NT)+ &
                                           DIA(ISTIA+NIA*(NIO+NU-1)+NIO+NU))
    end do
  end do
  ISTIA = ISTIA+NIA**2
  ISTBM = ISTBM+NIA*NAE
  IASHI = IASHI+NAO
end do

end subroutine COVLP_Diag
