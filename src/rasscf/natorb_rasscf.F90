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

subroutine NatOrb_RASSCF(CMOO,SCR1,SCR2,SMAT,CMON,OCCN)
! RASSCF program: version IBM-3090: Output section
!
! PURPOSE: Calculation of natural orbitals from the
!          density matrix. These orbitals are written onto JOBIPH
!          in position IADR15(12), followed by the occupation
!          numbers in IADR15(13).
!          The calculation is performed for each of the NROOT
!          density matrices obtained in an average CASSCF calc.
!          Called from MAIN before OUTCTL
!
!      ****** IBM 3090 MOLCAS Release: 90 02 22 ******

use Active_Space_Check, only: Act_NatOrb
use rasscf_global, only: iADR15, KSDFT, lRoots, NACPAR, NACPR2
use PrintLevel, only: DEBUG, USUAL
use output_ras, only: IPRLOC
use rasscf_files, only: JOBIPH
use Orbital_Spaces, only: NASH, NBAS, NFRO, NISH, NSYM, NTOT, NTOT2
use Definitions, only: wp, iwp, u6

#include "intent.fh"

implicit none
real(kind=wp), intent(in) :: CMOO(*)
real(kind=wp), intent(_OUT_) :: SCR1(*), SCR2(*), SMAT(*), CMON(*), OCCN(*)
integer(kind=iwp) :: I, IB, IBAS, iDisk, IEND, iOff, iPrLev, IST, ISYM, J, jDisk, kRoot

IPRLEV = IPRLOC(7)
iDisk = IADR15(12)
jDisk = IADR15(3)

do kRoot=1,lRoots
  if ((KSDFT == 'SCF') .and. (IPRLEV >= USUAL)) then
    write(u6,*)
    write(u6,'(6X,A,I3)') 'Natural orbitals and occupation numbers for root',kRoot
  end if
  call DDaFile(JOBIPH,2,SCR1,NACPAR,jDisk)
  call DDaFile(JOBIPH,0,SCR1,NACPAR,jDisk)
  call DDaFile(JOBIPH,0,SCR1,NACPR2,jDisk)
  call DDaFile(JOBIPH,0,SCR1,NACPR2,jDisk)
  call Act_NatOrb(SCR1,CMOO,CMON,OCCN)
  if ((KSDFT == 'SCF') .and. (IPRLEV >= USUAL)) then
    IB = 0
    do ISYM=1,NSYM
      IST = IB+NFRO(ISYM)+NISH(ISYM)+1
      IEND = IST+NASH(ISYM)-1
      if (NASH(ISYM) > 0) write(u6,'(6X,A3,I2,A1,10F11.6,/,(12X,10F11.6))') 'sym',iSym,':',(OCCN(I),I=IST,IEND)
      IB = IB+NBAS(ISYM)
    end do
  end if

  ! ORTHOGONALIZE NEW MO'S

  call SUPSCH(SMAT,CMOO,CMON)
  call ORTHO_RASSCF(SMAT,SCR1,CMON,SCR2)

  ! Place NOs wrt decreasing order of OCCN
  !***  GLM commented it off for this reordering is not consistent
  !GLM throughout Molcas
  !
  !iOff = 0
  !jOff = 0
  !do iSym=1,nSym
  !  NB = nBas(iSym)
  !  NAO = nAsh(iSym)
  !  IA = 1+iOff+nBas(iSym)*(nFro(iSym)+nIsh(iSym))
  !  JA = 1+jOff+nFro(iSym)+nIsh(iSym)
  !  call Order_Arrays('decr',CMON(IA),NB,NAO,OCCN(JA),SCR1)
  !  iOff = iOff+NB**2
  !  jOff = jOff+NB
  !end do

  if (IPRLEV >= DEBUG) then
    write(u6,*)
    write(u6,*) ' CMON in NATORB_RASSCF after ORDER_ARRAYS'
    write(u6,*) ' ---------------------'
    write(u6,*)
    ioff = 0
    do iSym=1,nSym
      iBas = nBas(iSym)
      if (iBas /= 0) then
        write(u6,*) 'Sym =',iSym
        do i=1,iBas
          write(u6,*) (CMON(ioff+iBas*(i-1)+j),j=1,iBas)
        end do
        iOff = iOff+(iBas*iBas)
      end if
    end do
  end if

  ! Write new molecular orbitals and occupation numbers to JOBIPH

  call DDAFILE(JOBIPH,1,CMON,NTOT2,iDisk)
  call DDAFILE(JOBIPH,1,OCCN,NTOT,iDisk)
end do

end subroutine NatOrb_RASSCF
