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

subroutine CalcDB(nMult,nGrdPt,natom,nAtQM,IsMM,iQM,TTT,DTTT,ExtPot,DB)
! dB/dq_iQM = dTTT * V_ext + TTT * dV_ext, for the single QM atom iQM
! With charge enforcement (QCON, eq. 28/34 of Huix-Rotllant & Ferre, JCTC 17,
! 538 (2021)), the external potential coefficients of the monopole operators
! are Ext(1,A)-PhiAv, so that
!   dB' = dTTT * V_ext' + TTT * dV_ext'
! with dV_ext'(1,A)/dq_(l,C) = Ext(l+1,A)*delta_AC - Ext(l+1,C)/N_QM

use espf_global, only: MxExtPotComp, DoQCon, PhiAv, DoCEFld
use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Zero, One
use Definitions, only: wp, iwp, u6

implicit none
integer(kind=iwp), intent(in) :: nMult, nGrdPt, natom, nAtQM, IsMM(natom), iQM
real(kind=wp), intent(in) :: TTT(nGrdPt,nMult), DTTT(nMult,nGrdPt,3), ExtPot(MxExtPotComp,natom)
real(kind=wp), intent(out) :: DB(nGrdPt,3)
integer(kind=iwp) :: iAt, iMlt, iOrd, iPL, iPnt, jAt, jPnt, jQM, nOrd
real(kind=wp) :: MTot = Zero, wC
real(kind=wp), allocatable :: ExtQ(:,:), Mass(:), TTTsum(:)
integer(kind=iwp), external :: iPL_espf

iPL = iPL_espf()

if (iPL >= 4) call RecPrt('TTT in calcdb',' ',TTT,nMult,nGrdPt)
nOrd = nMult/nAtQM

! Charge enforcement: modified external potential coefficients and
! TTTsum(p) = sum_B TTT(p, monopole row of B), used for dPhiAv/dq

if (DoQCon .or. DoCEFld) then
  call mma_allocate(TTTsum,nGrdPt,label='TTTsum')
  TTTsum(:) = Zero
  do iPnt=1,nGrdPt
    jQM = 0
    do jAt=1,natom
      if (IsMM(jAt) /= 0) cycle
      jQM = jQM+1
      TTTsum(iPnt) = TTTsum(iPnt)+TTT(iPnt,nOrd*(jQM-1)+1)
    end do
  end do
end if
if (DoQCon) then
  call mma_allocate(ExtQ,MxExtPotComp,natom,label='ExtQ')
  ExtQ(:,:) = ExtPot(:,:)
  jQM = 0
  do jAt=1,natom
    if (IsMM(jAt) /= 0) cycle
    jQM = jQM+1
    ExtQ(1,jAt) = ExtPot(1,jAt)-PhiAv
  end do
end if
! For a constant electric field the external potential is referenced to the
! center of mass (see espf_cefld), which moves together with the nuclei, so that
! dExt(1,A)/dq_(l,C) = Ext(l+1,A)*(delta_AC - m_C/M) and
! dPhiAv/dq_(l,C) = Ext(l+1,C)/N_QM - (m_C/M)*Ext(l+1)

if (DoCEFld) then
  call mma_allocate(Mass,natom,label='ESPFMass')
  call Get_Mass(Mass,natom)
  MTot = sum(Mass(:))
end if

! Cartesian index of the QM atom number iQM

iAt = 0
jQM = 0
do jAt=1,natom
  if (IsMM(jAt) /= 0) cycle
  jQM = jQM+1
  if (jQM == iQM) iAt = jAt
end do
if (iAt == 0) then
  write(u6,'(A,I4)') ' Error in espf/calcdb: iQM out of range, iQM = ',iQM
  call Abend()
end if

do iPnt=1,nGrdPt
  wC = Zero
  if (DoCEFld) wC = Mass(iAt)/MTot
  DB(iPnt,:) = TTT(iPnt,nOrd*(iQM-1)+1)*ExtPot(2:4,iAt)
  if (DoCEFld) DB(iPnt,:) = DB(iPnt,:)-wC*TTTsum(iPnt)*ExtPot(2:4,iAt)
  if (DoQCon) DB(iPnt,:) = DB(iPnt,:)-TTTsum(iPnt)*ExtPot(2:4,iAt)*(One/real(nAtQM,kind=wp)-wC)
  if (nOrd == 4) then
    DB(iPnt,1) = DB(iPnt,1)+TTT(iPnt,nOrd*(iQM-1)+2)*ExtPot(5,iAt)+ &
                                TTT(iPnt,nOrd*(iQM-1)+3)*ExtPot(8,iAt)+ &
                                TTT(iPnt,nOrd*(iQM-1)+4)*ExtPot(9,iAt)
    DB(iPnt,2) = DB(iPnt,2)+TTT(iPnt,nOrd*(iQM-1)+2)*ExtPot(8,iAt)+ &
                                TTT(iPnt,nOrd*(iQM-1)+3)*ExtPot(6,iAt)+ &
                                TTT(iPnt,nOrd*(iQM-1)+4)*ExtPot(10,iAt)
    DB(iPnt,3) = DB(iPnt,3)+TTT(iPnt,nOrd*(iQM-1)+2)*ExtPot(9,iAt)+ &
                                TTT(iPnt,nOrd*(iQM-1)+3)*ExtPot(10,iAt)+ &
                                TTT(iPnt,nOrd*(iQM-1)+4)*ExtPot(7,iAt)
  end if
  jQM = 0
  do jAt=1,natom
    if (IsMM(jAt) /= 0) cycle
    jQM = jQM+1
    do iOrd=1,nOrd
      iMlt = nOrd*(jQM-1)+iOrd
      if (DoQCon) then
        DB(iPnt,:) = DB(iPnt,:)+DTTT(iMlt,iPnt,:)*ExtQ(iOrd,jAt)
      else
        DB(iPnt,:) = DB(iPnt,:)+DTTT(iMlt,iPnt,:)*ExtPot(iOrd,jAt)
      end if
    end do
  end do
end do

if (DoQCon) call mma_deallocate(ExtQ)
if (DoQCon .or. DoCEFld) call mma_deallocate(TTTsum)
if (DoCEFld) call mma_deallocate(Mass)

! Some printing for debug

if (iPL >= 4) then
  write(u6,*) 'dB/dq_i for i = ',iQM
  do jPnt=1,nGrdPt
    write(u6,1234) jPnt,DB(jPnt,:)
  end do
end if

1234 format(I6,3es13.6)

end subroutine CalcDB
