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

!> The determinants of a wave function of the configuration table ICNFTAB
!> (MKCONF) and the spin table ISPNTAB (PROTOSD) in the order of SYGTOSD
!> and of RASSI's determinant output: number of open shells (MINOP..MAXOP),
!> configurations in the order of the table, spin determinants in the
!> order of the spin table. Blocks without determinants (SD_Row_Dims gives
!> zero) are skipped. nCnfTab, nSpnTab: the lengths of the tables (their
!> first elements).
module SD_Rows

use Molcas, only: MxSym
use Definitions, only: iwp

implicit none
private

! offsets in the tables (see MKCONF and PROTOSD)
integer(kind=iwp), parameter :: KSPNINF = 9, NHEAD = 10

public :: SD_Det_Occ, SD_Occ_Text, SD_Orb_Sym, SD_Row_Dims

contains

!> The configurations (NCNF), spin couplings (NCPL) and spin determinants
!> (NSPD) of the block with NOPEN open shells in the symmetry of ICNFTAB;
!> all three are zero if the block holds no determinant.
subroutine SD_Row_Dims(nCnfTab,ICNFTAB,nSpnTab,ISPNTAB,NOPEN,NCNF,NCPL,NSPD)

  integer(kind=iwp), intent(in) :: nCnfTab, ICNFTAB(nCnfTab), nSpnTab, ISPNTAB(nSpnTab), NOPEN
  integer(kind=iwp), intent(out) :: NCNF, NCPL, NSPD
  integer(kind=iwp) :: IOP, KCNFINF, MINOP, NACTEL, NCLSD, NORB

  NCNF = 0
  NCPL = 0
  NSPD = 0
  NACTEL = ICNFTAB(3)
  NORB = ICNFTAB(4)
  MINOP = ICNFTAB(5)
  NCLSD = (NACTEL-NOPEN)/2
  if ((NCLSD < 0) .or. (2*NCLSD+NOPEN /= NACTEL) .or. (NCLSD+NOPEN > NORB)) return
  KCNFINF = Cnf_Inf(nCnfTab,ICNFTAB)
  IOP = NOPEN-MINOP
  if ((ICNFTAB(KCNFINF+3*(ICNFTAB(8)-1+ICNFTAB(7)*IOP)) == 0) .or. (ISPNTAB(KSPNINF+6*IOP+1) == 0) .or. &
      (ISPNTAB(KSPNINF+6*IOP+2) == 0)) return
  NCNF = ICNFTAB(KCNFINF+3*(ICNFTAB(8)-1+ICNFTAB(7)*IOP))
  NCPL = ISPNTAB(KSPNINF+6*IOP+1)
  NSPD = ISPNTAB(KSPNINF+6*IOP+2)

end subroutine SD_Row_Dims

!> The spin-orbital occupations OCCARR (1 or 0; spin orbital 2i-1 alpha,
!> 2i beta of orbital i of the table, NORB orbitals) of spin determinant
!> ISPD of configuration ICNF of the block with NOPEN open shells
subroutine SD_Det_Occ(nCnfTab,ICNFTAB,nSpnTab,ISPNTAB,NOPEN,ICNF,ISPD,NORB,OCCARR)

  integer(kind=iwp), intent(in) :: nCnfTab, ICNFTAB(nCnfTab), nSpnTab, ISPNTAB(nSpnTab), NOPEN, ICNF, ISPD, NORB
  integer(kind=iwp), intent(out) :: OCCARR(2*NORB)
  integer(kind=iwp) :: I, IEL, IEL1, IEL2, IFORM, IOCC, IOP, IORB, IREST, ISPN, IWORD, IWRD, KCNF, KCNFINF, KSPN, NCLSD, NOCC, &
                       NWRD, ORBARR(NORB)

  IFORM = ICNFTAB(10)
  IOP = NOPEN-ICNFTAB(5)
  NCLSD = (ICNFTAB(3)-NOPEN)/2
  NOCC = NCLSD+NOPEN
  KCNFINF = Cnf_Inf(nCnfTab,ICNFTAB)
  KCNF = ICNFTAB(KCNFINF+3*(ICNFTAB(8)-1+ICNFTAB(7)*IOP)+1)
  NWRD = ICNFTAB(KCNFINF+3*(ICNFTAB(8)-1+ICNFTAB(7)*IOP)+2)
  KSPN = ISPNTAB(KSPNINF+6*IOP+4)

  ! the occupied orbitals: closed shells first, then open shells
  IWORD = 0
  select case (IFORM)
    case (1)
      ORBARR(1:NOCC) = ICNFTAB(KCNF+NWRD*(ICNF-1):KCNF+NWRD*(ICNF-1)+NOCC-1)
    case (2,4)
      IEL2 = 0
      IEL1 = NCLSD
      do IORB=1,NORB
        if (IFORM == 2) then
          IOCC = ICNFTAB(KCNF-1+IORB+NWRD*(ICNF-1))
        else
          IWRD = (IORB+14)/15
          IREST = IORB+14-15*IWRD
          if (IREST == 0) IWORD = ICNFTAB(KCNF-1+IWRD+NWRD*(ICNF-1))
          IOCC = mod(IWORD,4)
          IWORD = IWORD/4
        end if
        if (IOCC == 1) then
          IEL1 = IEL1+1
          ORBARR(IEL1) = IORB
        else if (IOCC == 2) then
          IEL2 = IEL2+1
          ORBARR(IEL2) = IORB
        end if
      end do
    case (3)
      do IEL=1,NOCC
        IWRD = (3+IEL)/4
        IREST = (3+IEL)-4*IWRD
        if (IREST == 0) IWORD = ICNFTAB(KCNF-1+IWRD+NWRD*(ICNF-1))
        ORBARR(IEL) = mod(IWORD,256)
        IWORD = IWORD/256
      end do
  end select

  OCCARR(:) = 0
  do IEL=1,NCLSD
    OCCARR(2*ORBARR(IEL)-1) = 1
    OCCARR(2*ORBARR(IEL)) = 1
  end do
  do I=1,NOPEN
    ! the spin of each open shell: 1 alpha, 0 beta
    ISPN = ISPNTAB(KSPN-1+I+NOPEN*(ISPD-1))
    OCCARR(2*ORBARR(NCLSD+I)-ISPN) = 1
  end do

end subroutine SD_Det_Occ

!> The occupations OCCARR of SD_Det_Occ as characters: 2, u (alpha),
!> d (beta) or 0 per orbital
subroutine SD_Occ_Text(NORB,OCCARR,Occ)

  integer(kind=iwp), intent(in) :: NORB, OCCARR(2*NORB)
  character, intent(out) :: Occ(NORB)
  integer(kind=iwp) :: IORB
  character, parameter :: Code(0:3) = ['0','d','u','2']

  do IORB=1,NORB
    Occ(IORB) = Code(2*OCCARR(2*IORB-1)+OCCARR(2*IORB))
  end do

end subroutine SD_Occ_Text

!> The symmetry OrbSym(i) and the position OrbPos(i) among the active
!> orbitals of that symmetry of every orbital i of the configuration table
!> (NORB orbitals; ordered by partition, then symmetry; within a symmetry
!> the partitions follow each other)
subroutine SD_Orb_Sym(nCnfTab,ICNFTAB,NORB,OrbSym,OrbPos)

  integer(kind=iwp), intent(in) :: nCnfTab, ICNFTAB(nCnfTab), NORB
  integer(kind=iwp), intent(out) :: OrbSym(NORB), OrbPos(NORB)
  integer(kind=iwp) :: i, IGAS, IORB, ISYM, N, NSYM
  integer(kind=iwp) :: nUsed(MxSym)

  NSYM = ICNFTAB(7)
  nUsed(:) = 0
  IORB = 0
  do IGAS=1,ICNFTAB(9)
    do ISYM=1,NSYM
      ! the orbitals of symmetry ISYM in partition IGAS (KGSORB = NHEAD+1)
      N = ICNFTAB(NHEAD+1+ISYM+(NSYM+1)*IGAS)
      do i=1,N
        IORB = IORB+1
        nUsed(ISYM) = nUsed(ISYM)+1
        OrbSym(IORB) = ISYM
        OrbPos(IORB) = nUsed(ISYM)
      end do
    end do
  end do
  if (IORB /= NORB) call SysAbendMsg('SD_Orb_Sym','the partitions do not hold the orbitals of the table','')

end subroutine SD_Orb_Sym

!> The position of the configuration information in ICNFTAB (MKCONF)
function Cnf_Inf(nCnfTab,ICNFTAB) result(KCNFINF)

  integer(kind=iwp) :: KCNFINF
  integer(kind=iwp), intent(in) :: nCnfTab, ICNFTAB(nCnfTab)

  ! KGSORB = NHEAD+1, KGSLIM = KGSORB+(NSYM+1)*(NAPART+1)
  KCNFINF = NHEAD+1+(ICNFTAB(7)+1)*(ICNFTAB(9)+1)+2*ICNFTAB(9)

end function Cnf_Inf

end module SD_Rows
