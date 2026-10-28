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

subroutine LA_Morok(nAtom,CorG,iMode)
! Morokuma's scaling scheme:
!   k = (q_LA - q_QM)/(q_MM - q_QM), k = constant
!
! iMode = 1 => the LA gradient is distributed
! on the frontier QM and MM atoms according to:
! dE/dq_QM = dE/dq_QM + dE/dq_LA * dq_LA/dq_QM
! dE/dq_MM = dE/dq_MM + dE/dq_LA * dq_LA/dq_MM
!
! iMode = 2 => the LA position is updated
! q_LA = q_QM + k * (q_MM - q_QM)

use espf_global, only: MMI, MMO, QM
use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Zero, One
use Definitions, only: wp, iwp, u6

implicit none
integer(kind=iwp), intent(in) :: nAtom, iMode
real(kind=wp), intent(inout) :: CorG(3,nAtom)
integer(kind=iwp) :: iAt, iAtIn, iAtOut, iLA, iLink, iMM, iPL, IPotFl, iQM, ITkQMMM, nLink, nTot
real(kind=wp) :: Fact
logical(kind=iwp) :: DoTinker, Exists, Exists2, isOkLA, isOkMM, isOkQM, lMorok
character(len=256) :: Message
character(len=180) :: Line
character(len=10) :: ESPFKey
integer(kind=iwp), allocatable :: AT(:), DefLA(:,:), GroToMol(:)
real(kind=wp), allocatable :: FactLA(:)
character(len=180), external :: Get_Ln
integer(kind=iwp), external :: iPL_espf, IsFreeUnit

iPL = iPL_espf()
lMorok = .false.
DoTinker = .false.
call F_Inquire('ESPF.DATA',Exists)
if (Exists) then
  IPotFl = IsFreeUnit(1)
  call Molcas_Open(IPotFl,'ESPF.DATA')
  do
    Line = Get_Ln(IPotFl)
    ESPFKey = Line(1:10)
    if (ESPFKey == 'LA_MOROK  ') then
      lMorok = .true.
    else if (ESPFKey == 'TINKER    ') then
      DoTinker = .true.
    else if (ESPFKey == 'ENDOFESPF ') then
      exit
    end if
  end do
  close(IPotFl)
end if
if (.not. lMorok) return
#ifdef _DEBUGPRINT_
iPL = 4
call RecPrt('LA_Morok: coord or grad:',' ',CorG,3,nAtom)
#endif

! Tinker part

Exists = .false.
if (DoTinker) then
  call F_Inquire('QMMM',Exists)
end if
if (Exists) then
  ITkQMMM = IsFreeUnit(25)
  call Molcas_Open(ITkQMMM,'QMMM')
  Line = ' '
  do while (index(Line,'TheEnd ') == 0)
    Line = Get_Ln(ITkQMMM)
    if (index(Line,'LAH') /= 0) then
      call Get_I1(2,iLA)
      call Get_I1(3,iMM)
      call Get_I1(4,iQM)
      call Get_F1(5,Fact)
      if ((iMM < 1) .or. (iQM < 1)) then
        write(u6,*) 'LA_Morok: link atoms badly defined'
        write(u6,*) '          check each LA connectivity'
        call Quit_OnUserError()
      end if
#     ifdef _DEBUGPRINT_
      write(u6,*)
      write(u6,*) 'LA_Morok: LAH ',iLA,' between ',iQM,' and ',iMM
      write(u6,*) '          scaling factor : ',Fact
#     endif
      if (iMode == 1) then
        if (iPL >= 2) write(u6,*) 'LA_Morok: scaling gradients'
        CorG(:,iQM) = CorG(:,iQM)+CorG(:,iLA)*(One-Fact)
        CorG(:,iMM) = CorG(:,iMM)+CorG(:,iLA)*Fact
        CorG(:,iLA) = Zero
      else if (iMode == 2) then
        if (iPL >= 2) write(u6,*) 'LA_Morok: updating positions'
        CorG(:,iLA) = CorG(:,iQM)+(CorG(:,iMM)-Corg(:,iQM))*Fact
      else
        write(u6,*) 'LA_Morok: wrong iMode'
        call Quit_OnUserError()
      end if
    end if
  end do
  close(ITkQMMM)
end if

#ifdef _DEBUGPRINT_
call RecPrt('LA_Morok: coord or grad:',' ',CorG,3,nAtom)
#endif

end subroutine LA_Morok
