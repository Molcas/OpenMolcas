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
subroutine RASSI_SD_Tables(ICASE,NSYM,NRS1,NRS2,NRS3,NASHT,NACTE,NHOL1,NELE3,MPLET,MSPROJ,LSYM,NDET)
! Define the determinant structures ('tables') of one RASSI wave function
! (ICASE = 1 or 2):
! REST1/2, CNFTAB1/2, FSBTAB1/2, SPNTAB1/2 and TRANS1/2 (RASSI_SD_Data).
! The RAS space (NRS1, NRS2, NRS3 orbitals per symmetry, at most NHOL1
! holes in RAS1 and NELE3 electrons in RAS3) is described as three GAS
! partitions. NDET is the number of determinants.

use RASSI_SD_Data, only: CNFTAB1, CNFTAB2, FSBTAB1, FSBTAB2, REST1, REST2, SD_Print, SPNTAB1, SPNTAB2, SSTAB, TRANS1, TRANS2
use Definitions, only: iwp

implicit none
integer(kind=iwp), intent(in) :: ICASE, NSYM, NRS1(NSYM), NRS2(NSYM), NRS3(NSYM), NASHT, NACTE, NHOL1, NELE3, MPLET, MSPROJ, LSYM
integer(kind=iwp), intent(out) :: NDET
integer(kind=iwp), parameter :: NGAS = 3
integer(kind=iwp) :: IE1, IE1MN, IE1MX, IE2, IE2MN, IE2MX, IE3, IE3MN, IE3MX, IFORM, IOP1, IOP2, IOP3, MAXOP, MINOP, &
                     NGASLIM(2,NGAS), NGASORB(NSYM,NGAS), NGL11, NGL12, NGL13, NGL21, NGL22, NGL23, NRS1T, NRS2T, NRS3T

NGASORB(:,1) = NRS1(:)
NGASORB(:,2) = NRS2(:)
NGASORB(:,3) = NRS3(:)
NRS1T = sum(NRS1)
NRS2T = sum(NRS2)
NRS3T = sum(NRS3)

!PAM2008: The old MAXOP was far too generous:
!MAXOP = NASHT
!PAM2008: MAXOP is determined by RAS restrictions:
! Preliminary ranges of nr of electrons:
IE1MN = max(0,2*NRS1T-NHOL1)
IE1MX = 2*NRS1T
IE3MN = max(0,NACTE-IE1MX-2*NRS2T)
IE3MX = min(2*NRS3T,NELE3)
IE2MN = max(0,NACTE-IE1MX-IE3MX)
IE2MX = min(2*NRS2T,NACTE-IE1MN-IE3MN)
! Preliminary NGASLIM:
NGL11 = IE1MX
NGL21 = IE1MN
NGL12 = IE2MX
NGL22 = IE2MN
NGL13 = IE3MX
NGL23 = IE3MN
! Start with MAXOP=0, then increase:
MAXOP = 0
! Loop over possible ranges:
do IE1=IE1MN,IE1MX
  IOP1 = min(IE1,(2*NRS1T-IE1))
  if (IOP1 >= 0) then
    do IE3=IE3MN,IE3MX
      IOP3 = min(IE3,(2*NRS3T-IE3))
      if (IOP3 >= 0) then
        IE2 = NACTE-IE1-IE3
        IOP2 = min(IE2,(2*NRS2T-IE2))
        if (IOP2 >= 0) then
          ! Actually possible combination:
          MAXOP = max(MAXOP,IOP1+IOP2+IOP3)
          NGL11 = min(NGL11,IE1)
          NGL21 = max(NGL21,IE1)
          NGL12 = min(NGL12,IE2)
          NGL22 = max(NGL22,IE2)
          NGL13 = min(NGL13,IE3)
          NGL23 = max(NGL23,IE3)
        end if
      end if
    end do
  end if
end do
NGASLIM(1,1) = NGL11
NGASLIM(2,1) = NGL21
NGASLIM(1,2) = NGL12
NGASLIM(2,2) = NGL22
NGASLIM(1,3) = NGL13
NGASLIM(2,3) = NGL23

IFORM = 1
MINOP = 0
call NEWGASTAB(NSYM,NGAS,NGASORB,NGASLIM,ICASE)
if (SD_Print >= 4) then
  if (ICASE == 1) then
    call PRGASTAB(REST1)
  else
    call PRGASTAB(REST2)
  end if
end if

! At present, we will only annihilate, at most 2 electrons will
! be removed. This limits the possible MAXOP:
MAXOP = min(MAXOP+1,NACTE,NASHT)
call NEWCNFTAB(NACTE,NASHT,MINOP,MAXOP,LSYM,NGAS,NGASORB,NGASLIM,IFORM,ICASE)
if (SD_Print >= 4) then
  if (ICASE == 1) then
    call PRCNFTAB(CNFTAB1,100)
  else
    call PRCNFTAB(CNFTAB2,100)
  end if
end if

if (ICASE == 1) then
  call NEWFSBTAB(NACTE,MSPROJ,LSYM,REST1,SSTAB,ICASE)
  if (SD_Print >= 4) call PRFSBTAB(FSBTAB1)
  NDET = FSBTAB1(5)
else
  call NEWFSBTAB(NACTE,MSPROJ,LSYM,REST2,SSTAB,ICASE)
  if (SD_Print >= 4) call PRFSBTAB(FSBTAB2)
  NDET = FSBTAB2(5)
end if

call NEWSCTAB(MINOP,MAXOP,MPLET,MSPROJ,ICASE)
!PAM2009: Put in impossible call to PRSCTAB, just so code analyzers
! do not get their knickers into a twist.
if (SD_Print > 4) then
  if (ICASE == 1) then
    call PRSCTAB(SPNTAB1,TRANS1)
  else
    call PRSCTAB(SPNTAB2,TRANS2)
  end if
end if

end subroutine RASSI_SD_Tables
