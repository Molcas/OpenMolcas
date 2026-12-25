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

subroutine espf_write(Mltp,nMult,IsMM,natom)
! The run settings and flags (MltOrd, iRMax, DeltaR, iGrdTyp, nLebPt,
! nGrdPt, DoTinker, lMorok, DoCEFld, DoQCon, Show_espf, Forces) are
! taken from the espf_global module variables

use espf_global, only: MltOrd, iRMax, DeltaR, iGrdTyp, nLebPt, nGrdPt, DoTinker, lMorok, DoCEFld, DoQCon, Show_espf, Forces
use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Zero
use Definitions, only: wp, iwp, u6

implicit none
integer(kind=iwp), intent(in) :: nMult, natom, IsMM(natom)
real(kind=wp), intent(in) :: Mltp(nMult)
integer(kind=iwp) :: iAt, iMlt, iPL, IPotFl, ITkQMMM
real(kind=wp) :: EQMMM
logical(kind=iwp) :: Exists
real(kind=wp), allocatable :: Grad(:,:)
integer(kind=iwp), external :: iPL_espf, IsFreeUnit

! Espf data are saved

iPL = iPL_espf()

! Save data in the ESPF.DATA file

IPotFl = IsFreeUnit(12)
call Molcas_Open(IPotFl,'ESPF.DATA')
write(IPotFl,'(A10,I10)') 'MLTORD    ',MltOrd/4
write(IPotFl,'(A10,I10)') 'IRMAX     ',iRMax
write(IPotFl,'(A10,ES27.20)') 'DELTAR    ',DeltaR
write(IPotFl,'(A10,I10)') 'GRIDTYPE  ',iGrdTyp
write(IPotFl,'(A10,I10)') 'LEBORD    ',nLebPt
write(IPotFl,'(A10,I10)') 'GRID      ',nGrdPt
if (DoTinker) write(IPotFl,'(A)') 'TINKER'
if (lMorok) write(IPotFl,'(A)') 'LA_MOROK'
if (DoCEFld) write(IPotFl,'(A)') 'CEFLD'
if (DoQCon) then
  write(IPotFl,'(A)') 'QCON'
else
  write(IPotFl,'(A)') 'NOQCON'
end if
if (nMult > 0) then
  write(IPotFl,'(A10,I10)') 'MULTIPOLE ',nMult
  iMlt = 1
  do iAt=1,natom
    if (IsMM(iAt) == 0) then
      if (MltOrd == 1) then
        write(IPotFl,'(I6,4F15.8)') iAt,Mltp(iMlt),Zero,Zero,Zero
      else
        write(IPotFl,'(I6,4F15.8)') iAt,Mltp(iMlt:iMlt+3)
      end if
      iMlt = iMlt+MltOrd
    end if
  end do
end if
write(IPotFl,'(A)') 'ENDOFESPF'
close(IPotFl)

if (Show_espf .or. (iPL >= 4)) then
  write(u6,'(/,A,/)') ' Informations found in the ESPF data file:'
  write(u6,'(A10,I10)') ' MLTORD   ',MltOrd/4
  write(u6,'(A10,I10)') ' IRMAX    ',iRMax
  write(u6,'(A10,F12.9)') ' DELTAR   ',DeltaR
  write(u6,'(A10,I10)') ' GRIDTYPE ',iGrdTyp
  write(u6,'(A10,I10)') ' LEBORD   ',nLebPt
  write(u6,'(A10,I10)') ' GRID     ',nGrdPt
  if (DoTinker) write(u6,'(A)') ' TINKER'
  if (lMorok) write(u6,'(A)') ' LA_MOROK'
  if (DoCEFld) write(u6,'(A)') ' CEFLD'
  if (DoQCon) then
    write(u6,'(A)') ' QCON'
  else
    write(u6,'(A)') ' NOQCON'
  end if
  if (nMult > 0) then
    write(u6,'(A10,I10)') ' MULTIPOLE ',nMult
    iMlt = 1
    do iAt=1,natom
      if (IsMM(iAt) == 0) then
        if (MltOrd == 1) then
          write(u6,'(I6,4F15.8)') iAt,Mltp(iMlt),Zero,Zero,Zero
        else
          write(u6,'(I6,4F15.8)') iAt,Mltp(iMlt:iMlt+3)
        end if
        iMlt = iMlt+MltOrd
      end if
    end do
  end if
  write(u6,'(A)') ' ENDOFESPF'
end if

! Special case: Tinker is the driver of the QM/MM calculation.
! QM energy + gradient + ESPF multipoles are stored into the QMMM file

call F_Inquire('QMMM',Exists)
if (Exists .and. Forces .and. (.not. DoTinker)) then
  ITkQMMM = IsFreeUnit(15)
  call Molcas_Open(ITkQMMM,'QMMM')
  call Get_dScalar('Last energy',EQMMM)
  write(ITkQMMM,'(F12.7,I5)') EQMMM,MltOrd/4
  call mma_allocate(Grad,3,nAtom,Label='Grad')
  call Get_dArray_chk('GRAD',Grad,3*nAtom)
  iMlt = 1
  do iAt=1,natom
    write(ITkQMMM,'(7F12.7)') Grad(1:3,iAt),Mltp(iMlt:iMlt+MltOrd-1)
    iMlt = iMlt+MltOrd
  end do
  close(ITkQMMM)
  call mma_deallocate(Grad)
  close(ITkQMMM)
end if

end subroutine espf_write
