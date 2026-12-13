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

subroutine COVLP_Apply(VIN,W,DIA,nIAIA,PA,nPA,SXN,nSXS,V2,Y)
! Metric of the super-CI basis applied to a vector: W = S*VIN, with S the (symmetric) overlap that COVLP evaluates as
! OVL = C1IN^T S C2IN. Term by term the gradient of COVLP with respect to C1IN (same blocks, same scaling SXN, same
! 1.0e-6 shift of the Brillouin-state overlaps). V2, Y are scratch (NSXS each).

use Index_Functions, only: iTri
use rasscf_global, only: NROOT
use Orbital_Spaces, only: NASH, NISH, NSSH, NSYM
use BLAS_wrappers, only: dgemm_
use Constants, only: Zero, One, Two, Four
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: nIAIA, nPA, NSXS
real(kind=wp), intent(in) :: VIN(NROOT+NSXS), DIA(nIAIA), PA(nPA), SXN(NSXS)
real(kind=wp), intent(out) :: W(NROOT+NSXS), V2(NSXS), Y(NSXS)
integer(kind=iwp) :: IASHI, IASHJ, IC1, IC2, ISTBM, ISTC2, ISTIA, ISYM, JSYM, NAE, NAEJ, NAO, NAOJ, NEO, NIA, NIAJ, NIO, NIOJ, NP, &
                     NQ, NT, NTT, NTUT, NTUVX, NU, NUT, NV, NVT, NVXT, NX, NXT
real(kind=wp) :: FAC, PRQS, TERM

W(1:NROOT) = VIN(1:NROOT)
W(NROOT+1:NROOT+NSXS) = 1.0e-6_wp*VIN(NROOT+1:NROOT+NSXS)
V2(:) = SXN(:)*VIN(NROOT+1:NROOT+NSXS)
Y(:) = Zero

! p is secondary (p = q = a): Y(:,a) = DIA * V2(:,a)
ISTIA = 0
ISTBM = 0
do ISYM=1,NSYM
  NIO = NISH(ISYM)
  NAO = NASH(ISYM)
  NIA = NIO+NAO
  NEO = NSSH(ISYM)
  NAE = NAO+NEO
  if ((NIA /= 0) .and. (NEO /= 0)) &
    call DGEMM_('N','N',NIA,NEO,NIA,One,DIA(ISTIA+1),NIA,V2(ISTBM+1+NIA*NAO),NIA,Zero,Y(ISTBM+1+NIA*NAO),NIA)
  ISTIA = ISTIA+NIA**2
  ISTBM = ISTBM+NIA*NAE
end do

ISTIA = 0
ISTBM = 0
IASHI = 0
do ISYM=1,NSYM
  NIO = NISH(ISYM)
  NAO = NASH(ISYM)
  NIA = NIO+NAO
  NEO = NSSH(ISYM)
  NAE = NAO+NEO

  ! r is inactive (r = s = i); p and q are active
  if ((NIO /= 0) .and. (NAO /= 0)) then
    IC1 = ISTBM
    do NP=NIO+1,NIA
      IC2 = ISTBM
      do NQ=NIO+1,NIA
        FAC = -DIA(ISTIA+NIA*(NP-1)+NQ)
        if (NP == NQ) FAC = FAC+Two
        Y(IC1+1:IC1+NIO) = Y(IC1+1:IC1+NIO)+FAC*V2(IC2+1:IC2+NIO)
        IC2 = IC2+NIA
      end do
      IC1 = IC1+NIA
    end do
  end if

  ! r,s active and p,q active (p,r = t,u; q,s = v,x)
  do NT=2,NAO
    NTT = NT+IASHI
    do NU=1,NT-1
      NUT = NU+IASHI
      NTUT = iTri(NTT,NUT)
      IASHJ = 0
      TERM = Zero
      ISTC2 = 0
      do JSYM=1,NSYM
        NAOJ = NASH(JSYM)
        NIOJ = NISH(JSYM)
        NIAJ = NIOJ+NAOJ
        NAEJ = NAOJ+NSSH(JSYM)
        if (NAOJ > 1) then
          do NV=2,NAOJ
            NVT = NV+IASHJ
            do NX=1,NV-1
              NXT = NX+IASHJ
              NVXT = iTri(NVT,NXT)
              NTUVX = iTri(NTUT,NVXT)
              PRQS = -Four*PA(NTUVX)
              if (JSYM == ISYM) then
                if (NU == NX) PRQS = PRQS+DIA(ISTIA+NIA*(NT+NIO-1)+NV+NIO)
                if (NT == NV) PRQS = PRQS+DIA(ISTIA+NIA*(NU+NIO-1)+NX+NIO)
                if (NT == NX) PRQS = PRQS-DIA(ISTIA+NIA*(NU+NIO-1)+NV+NIO)
                if (NU == NV) PRQS = PRQS-DIA(ISTIA+NIA*(NT+NIO-1)+NX+NIO)
              end if
              TERM = TERM+PRQS*V2(ISTC2+NIAJ*(NV-1)+NIOJ+NX)
            end do
          end do
        end if
        ISTC2 = ISTC2+NIAJ*NAEJ
        IASHJ = IASHJ+NAOJ
      end do
      Y(ISTBM+NIA*(NT-1)+NIO+NU) = Y(ISTBM+NIA*(NT-1)+NIO+NU)+TERM
    end do
  end do

  ISTIA = ISTIA+NIA**2
  ISTBM = ISTBM+NIA*NAE
  IASHI = IASHI+NAO
end do

W(NROOT+1:NROOT+NSXS) = W(NROOT+1:NROOT+NSXS)+SXN(:)*Y(:)

end subroutine COVLP_Apply
