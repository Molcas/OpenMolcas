!ERI0***********************************************************************
! This file is part of OpenMolcas.                                     *
!                                                                      *
! OpenMolcas is free software; you can redistribute it and/or modify   *
! it under the terms of the GNU Lesser General Public License, v. 2.1. *
! OpenMolcas is distributed in the hope that it will be useful, but it *
! is provided "as is" and without any express or implied warranties.   *
! For more details see the full text of the license in the file        *
! LICENSE or in <http://www.gnu.org/licenses/>.                        *
!***********************************************************************

subroutine wfnsizes()
!***********************************************************************
!
! Compute various orbital sizes
!
!***********************************************************************

use Index_Functions, only: nTri_Elem, nTri3_Elem
use Molcas, only: MxAct, MxIna, MxOrb
use caspt2_global, only: NDREF, NPREF, NTAT, NTORB
use Orbital_Spaces, only: nAsh
use CI_Input, only: iSpin, nActel
use caspt2_module, only: iaSym, iExtIS, IINAIS, iiSym, iSCF, ISNAM, MxExt, nAes, nAmx, nAPart, nAPOrb, nAshT, nBas, nBasT, nBMx, &
                         nBSqT, nBTri, nDel, nDelT, nFro, nFroT, nG1, nG2, nG3Tot, nIes, nIMx, nInaBx, nIsh, nIshT, nOMx, nOrb, &
                         nOrbT, nOsh, nOSqT, nOTri, nRas1, nRas1T, nRas2, nRas2T, nRas3, nRas3T, nSecBx, nSes, nSMx, nSsh, nSshT, &
                         nSym, OrbNam
use Definitions, only: iwp, u6

implicit none
integer(kind=iwp) :: I, IEXT, IIABS, IINA, IO, IS, iSym, ITABS, ITOT, N123, NASHT2, NI, NS

NOSH(1:NSYM) = NISH(1:NSYM)+NASH(1:NSYM)
NSSH(1:NSYM) = NBAS(1:NSYM)-NFRO(1:NSYM)-NOSH(1:NSYM)-NDEL(1:NSYM)
NORB(1:NSYM) = NOSH(1:NSYM)+NSSH(1:NSYM)
NORBT = sum(NORB(1:NSYM))
NFROT = sum(NFRO(1:NSYM))
NDELT = sum(NDEL(1:NSYM))
NISHT = sum(NISH(1:NSYM))
NASHT = sum(NASH(1:NSYM))
NRAS1T = sum(NRAS1(1:NSYM))
NRAS2T = sum(NRAS2(1:NSYM))
NRAS3T = sum(NRAS3(1:NSYM))
NSSHT = sum(NSSH(1:NSYM))
NBAST = sum(NBAS(1:NSYM))
NOSQT = sum(NORB(1:NSYM)**2)
NBSQT = sum(NBAS(1:NSYM)**2)
NIMX = maxval(NISH(1:NSYM))
NAMX = maxval(NASH(1:NSYM))
NSMX = maxval(NSSH(1:NSYM))
NOMX = maxval(NORB(1:NSYM))
NBMX = maxval(NBAS(1:NSYM))
do ISYM=1,NSYM
  NIES(ISYM) = sum(NISH(1:ISYM-1))
  NAES(ISYM) = sum(NASH(1:ISYM-1))
  NSES(ISYM) = sum(NSSH(1:ISYM-1))
end do

! Set RHS Boxes to maximum size
NINABX = NIMX
NSECBX = NSMX
NBTRI = sum(nTri_Elem(NBAS(1:NSYM)))
NOTRI = sum(nTri_Elem(NORB(1:NSYM)))
! Size of orbital transformation arrays:
NTORB = 0
NTAT = 0
do ISYM=1,NSYM
  NI = NISH(ISYM)
  NS = NSSH(ISYM)
  ! the active partitions (RAS1, RAS2, RAS3 or the GAS spaces)
  N123 = sum(NAPORB(1:NAPART,ISYM)**2)
  NTAT = NTAT+N123
  NTORB = NTORB+NI**2+N123+NS**2
end do
! Sizes of DREF and PREF arrays:
NDREF = 1
NPREF = 1
! Sizes of GAMMA1, GAMMA2, and GAMMA3:
NG1 = 1
NG2 = 1
NG3TOT = 1
if (NASHT > 0) then
  NDREF = nTri_Elem(NASHT)
  NASHT2 = NASHT**2
  NPREF = nTri_Elem(NASHT2)
  NG1 = NASHT**2
  NG2 = NG1**2
  NG3TOT = nTri3_Elem(NG1)
end if

! Identify the wave function type
ISCF = 0
if ((ISPIN == NACTEL+1) .and. (NACTEL == NASHT)) ISCF = 2
if (NASHT == 0) ISCF = 1
if (NACTEL == 2*NASHT) ISCF = 1

!***********************************************************************
!
! Create orbital name vector
!
!***********************************************************************
IS = 0
ITOT = 0
IINA = 0
IEXT = 0
do ISYM=1,NSYM
  IO = 0
  do I=1,NFRO(ISYM)
    ITOT = ITOT+1
    IO = IO+1
    write(ORBNAM(ITOT),'(A2,I1,A1,I3.3,1X)') 'Fr',ISYM,'.',IO
  end do
  do I=1,NISH(ISYM)
    ITOT = ITOT+1
    IINA = IINA+1
    IINAIS(IINA) = ITOT
    IO = IO+1
    write(ORBNAM(ITOT),'(A2,I1,A1,I3.3,1X)') 'In',ISYM,'.',IO
  end do
  do I=1,NASH(ISYM)
    ITOT = ITOT+1
    IO = IO+1
    write(ORBNAM(ITOT),'(A2,I1,A1,I3.3,1X)') 'Ac',ISYM,'.',IO
  end do
  do I=1,NSSH(ISYM)
    ITOT = ITOT+1
    IEXT = IEXT+1
    IEXTIS(IEXT) = ITOT
    IO = IO+1
    write(ORBNAM(ITOT),'(A2,I1,A1,I3.3,1X)') 'Se',ISYM,'.',IO
    IS = IS+1
    ISNAM(IS) = ORBNAM(ITOT)
  end do
  do I=1,NDEL(ISYM)
    ITOT = ITOT+1
    IO = IO+1
    write(ORBNAM(ITOT),'(A2,I1,A1,I3.3,1X)') 'De',ISYM,'.',IO
  end do
end do

!***********************************************************************
!
! Precompute table sizes
!
!***********************************************************************
IIABS = 0
ITABS = 0
do ISYM=1,NSYM
  do I=1,NORB(ISYM)
    if (I <= NISH(ISYM)) then
      IIABS = IIABS+1
      IISYM(IIABS) = ISYM
    else if (I <= NISH(ISYM)+NASH(ISYM)) then
      ITABS = ITABS+1
      IASYM(ITABS) = ISYM
    end if
  end do
end do

! Check consistency of the orbitals
if (NISHT > MXINA) then
  call WarningMessage(2,'Too many inactive orbitals.')
  write(u6,'(a,2i8)') ' NISHT >  MXINA:',NISHT,MXINA
  call Quit_OnUserError()
end if
if (NASHT > MXACT) then
  call WarningMessage(2,'Too many active orbitals.')
  write(u6,'(a,2i8)') ' NASHT > MXACT:',NASHT,MXACT
  call Quit_OnUserError()
end if
if (NSSHT > MXEXT) then
  call WarningMessage(2,'Too many secondary orbitals.')
  write(u6,'(a,2i8)') ' NSSHT > MXEXT:',NSSHT,MXEXT
  call Quit_OnUserError()
end if
if (NBAST > MXORB) then
  call WarningMessage(2,'Too many basis functions.')
  write(u6,'(a,2i8)') ' NBAST > MXORB:',NBAST,MXORB
  call Quit_OnUserError()
end if

! GG-Nov04  The following informations must be passed to the Cholesky
! transformation section through RunFile. COMMON blocks cannot be
! used due to several conflicts.
call Put_iScalar('nSym',nSym)
call Put_iArray('nFroPT',nFro,nSym)
call Put_iArray('nIsh',nIsh,nSym)
call Put_iArray('nAsh',nAsh,nSym)
call Put_iArray('nDelPT',nDel,nSym)
call Put_iArray('nBas',nBas,nSym)

end subroutine wfnsizes
