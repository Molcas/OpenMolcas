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

subroutine CalcDB(nMult,nGrdPt,natom,nAtQM,IsMM,TTT,DTTT,ExtPot,DB)
! dB = dTTT * V_ext + TTT * dV_ext
! With charge enforcement (QCON, eq. 28/34 of Huix-Rotllant & Ferre, JCTC 17,
! 538 (2021)), the external potential coefficients of the monopole operators
! are Ext(1,A)-PhiAv, so that
!   dB' = dTTT * V_ext' + TTT * dV_ext'
! with dV_ext'(1,A)/dq_(l,C) = Ext(l+1,A)*delta_AC - Ext(l+1,C)/N_QM

use espf_global, only: MxExtPotComp, DoQCon, PhiAv
use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Zero
use Definitions, only: wp, iwp, u6

implicit none
integer(kind=iwp), intent(in) :: nMult, nGrdPt, natom, nAtQM, IsMM(natom)
real(kind=wp), intent(in) :: TTT(nGrdPt,nMult), DTTT(nMult,nGrdPt,3,nAtQM), ExtPot(MxExtPotComp,natom)
real(kind=wp), intent(out) :: DB(nGrdPt,3,nAtQM)
integer(kind=iwp) :: iAt, iMlt, iOrd, iPL, iPnt, iQM, jAt, jPnt, jQM, nOrd
real(kind=wp), allocatable :: ExtQ(:,:), TTTsum(:)
integer(kind=iwp), external :: iPL_espf

iPL = iPL_espf()

if (iPL >= 4) call RecPrt('TTT in calcdb',' ',TTT,nMult,nGrdPt)
nOrd = nMult/nAtQM

! Charge enforcement: modified external potential coefficients and
! TTTsum(p) = sum_B TTT(p, monopole row of B), used for dPhiAv/dq

if (DoQCon) then
  call mma_allocate(ExtQ,MxExtPotComp,natom,label='ExtQ')
  ExtQ(:,:) = ExtPot(:,:)
  call mma_allocate(TTTsum,nGrdPt,label='TTTsum')
  TTTsum(:) = Zero
  jQM = 0
  do jAt=1,natom
    if (IsMM(jAt) /= 0) cycle
    jQM = jQM+1
    ExtQ(1,jAt) = ExtPot(1,jAt)-PhiAv
  end do
  do iPnt=1,nGrdPt
    jQM = 0
    do jAt=1,natom
      if (IsMM(jAt) /= 0) cycle
      jQM = jQM+1
      TTTsum(iPnt) = TTTsum(iPnt)+TTT(iPnt,nOrd*(jQM-1)+1)
    end do
  end do
end if

do iPnt=1,nGrdPt
  iQM = 0
  do iAt=1,natom
    if (IsMM(iAt) /= 0) cycle
    iQM = iQM+1
    DB(iPnt,:,iQM) = TTT(iPnt,nOrd*(iQM-1)+1)*ExtPot(2:4,iAt)
    if (DoQCon) DB(iPnt,:,iQM) = DB(iPnt,:,iQM)-TTTsum(iPnt)*ExtPot(2:4,iAt)/real(nAtQM,kind=wp)
    if (nOrd == 4) then
      DB(iPnt,1,iQM) = DB(iPnt,1,iQM)+TTT(iPnt,nOrd*(iQM-1)+2)*ExtPot(5,iAt)+ &
                                      TTT(iPnt,nOrd*(iQM-1)+3)*ExtPot(8,iAt)+ &
                                      TTT(iPnt,nOrd*(iQM-1)+4)*ExtPot(9,iAt)
      DB(iPnt,2,iQM) = DB(iPnt,2,iQM)+TTT(iPnt,nOrd*(iQM-1)+2)*ExtPot(8,iAt)+ &
                                      TTT(iPnt,nOrd*(iQM-1)+3)*ExtPot(6,iAt)+ &
                                      TTT(iPnt,nOrd*(iQM-1)+4)*ExtPot(10,iAt)
      DB(iPnt,3,iQM) = DB(iPnt,3,iQM)+TTT(iPnt,nOrd*(iQM-1)+2)*ExtPot(9,iAt)+ &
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
          DB(iPnt,:,iQM) = DB(iPnt,:,iQM)+DTTT(iMlt,iPnt,:,iQM)*ExtQ(iOrd,jAt)
        else
          DB(iPnt,:,iQM) = DB(iPnt,:,iQM)+DTTT(iMlt,iPnt,:,iQM)*ExtPot(iOrd,jAt)
        end if
      end do
    end do
  end do
end do

if (DoQCon) then
  call mma_deallocate(TTTsum)
  call mma_deallocate(ExtQ)
end if

! Some printing for debug

if (iPL >= 4) then
  do iQM=1,nAtQM
    write(u6,*) 'dB/dq_i for i = ',iQM
    do jPnt=1,nGrdPt
      write(u6,1234) jPnt,DB(jPnt,:,iQM)
    end do
  end do
end if

1234 format(I6,3es13.6)

end subroutine CalcDB
