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
subroutine SD_TDM1_Spin(LSYM1,MPLET1,MSPROJ1,IFSBTAB1,LSYM2,MPLET2,MSPROJ2,IFSBTAB2,ISSTAB,DET1,DET2,OrbTab,NASHT,SIJ,GAA,GAB, &
                        GBA,GBB)
! Given two CI expansions, using a biorthonormal set of SD's, calculate
! the overlap and the four spin blocks of the 1-particle transition
! density matrix, G(i,j) = <1|a+(i,s) a(j,s')|2>, indexed by the active
! orbitals in spin-orbital order (MKTDM1 maps them to the external order).

use Symmetry_Info, only: MUL
use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Zero
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: LSYM1, MPLET1, MSPROJ1, IFSBTAB1(*), LSYM2, MPLET2, MSPROJ2, IFSBTAB2(*), ISSTAB(*), OrbTab(*), &
                                 NASHT
real(kind=wp), intent(in) :: DET1(*), DET2(*)
real(kind=wp), intent(out) :: SIJ, GAA(NASHT,NASHT), GAB(NASHT,NASHT), GBA(NASHT,NASHT), GBB(NASHT,NASHT)
integer(kind=iwp) :: IORB, ISORB, ISYOP, JORB, JSORB, MS2OP, NASORB
real(kind=wp), allocatable :: SPD1(:)
real(kind=wp), external :: OVERLAP_RASSI

! Pick out nr of active orbitals from orbital table:
NASORB = ORBTAB(4)

! Overlap:
SIJ = Zero
if ((MPLET1 == MPLET2) .and. (MSPROJ1 == MSPROJ2)) SIJ = OVERLAP_RASSI(IFSBTAB1,IFSBTAB2,DET1,DET2)

! General 1-particle transition density matrix over the spin orbitals:
call mma_allocate(SPD1,NASORB**2,Label='SPD1')
SPD1(:) = Zero
ISYOP = MUL(LSYM1,LSYM2)
MS2OP = MSPROJ1-MSPROJ2
if (abs(MS2OP) <= 2) call SPIND(ISYOP,MS2OP,ORBTAB,ISSTAB,IFSBTAB1,IFSBTAB2,DET1,DET2,SPD1)

do JORB=1,NASHT
  JSORB = 2*JORB-1
  do IORB=1,NASHT
    ISORB = 2*IORB-1
    GAA(IORB,JORB) = SPD1(ISORB+NASORB*(JSORB-1))
    GAB(IORB,JORB) = SPD1(ISORB+NASORB*(JSORB))
    GBA(IORB,JORB) = SPD1(1+ISORB+NASORB*(JSORB-1))
    GBB(IORB,JORB) = SPD1(1+ISORB+NASORB*(JSORB))
  end do
end do

call mma_deallocate(SPD1)

end subroutine SD_TDM1_Spin
