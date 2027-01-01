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

! Keep the orbitals of the transition state of an IRC, and put them back when the backward leg starts.
!
! Action 'keep' (first iteration of the forward leg) copies the RasOrb, HDF5 and JobIph files of RASSCF, those that exist, to files
! IRC_TS.* in the work directory, and the RunFile record 'RASSCF orbitals' to 'IRC TS orbitals'.
! Action 'back' (when the leg changes) copies them back, so that RASSCF starts from the orbitals of the transition state whichever
! of them its input reads. The RasOrb and HDF5 files in MOLCAS_OUTPUT are replaced too, if they are there, since RASSCF looks for
! a file in the folder of submission before the work directory. With MOLCAS_SAVE=INCR those files are left alone.
!
! Every process has its own work directory and RunFile; only the master writes to MOLCAS_OUTPUT.
!
! A missing file or a failure to copy gives a warning and never stops the calculation. In a parallel run a failure on one process
! counts for all of them: otherwise the processes would start the backward leg from different orbitals.

subroutine IRC_TS_Orb(Action,iPrint)

use Para_Info, only: King
use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Zero
use Definitions, only: wp, iwp, u6

implicit none
character(len=*), intent(in) :: Action
integer(kind=iwp), intent(in) :: iPrint
integer(kind=iwp), parameter :: nFiles = 3
integer(kind=iwp) :: i, iErr, iStat, lOut, nCMO, nKept
logical(kind=iwp) :: Found, Found_Kept, Kept(nFiles), Failed
logical(kind=iwp), external :: Save_Orb_Method
character(len=8) :: Save_Mode
character(len=256) :: OutDir, Project
character(len=512) :: OutFile
real(kind=wp), allocatable :: CMO(:)
! The names are those of the program tables
character(len=*), parameter :: Current(nFiles) = ['RASORB','RASWFN','JOBIPH'], &
                               Copy(nFiles) = ['IRC_TS.RasOrb   ','IRC_TS.rasscf.h5','IRC_TS.JobIph   '], &
                               Output(2) = ['.RasOrb   ','.rasscf.h5']

if (.not. Save_Orb_Method()) return

Failed = .false.

if (Action == 'keep') then

  do i=1,nFiles
    call f_Inquire(Current(i),Found)
    if (.not. Found) cycle
    call Fcopy(Current(i),trim(Copy(i)),iErr)
    if (iErr /= 0) Failed = .true.
  end do
  call Any_Failed()

  call Qpg_dArray('RASSCF orbitals',Found,nCMO)
  if (Found .and. (.not. Failed)) then
    call mma_allocate(CMO,nCMO,Label='CMO')
    call Get_dArray('RASSCF orbitals',CMO,nCMO)
    call Put_dArray('IRC TS orbitals',CMO,nCMO)
    call mma_deallocate(CMO)
  else
    ! A record of length one marks an incomplete copy: nothing will be put back
    call Put_dArray('IRC TS orbitals',[Zero],1)
  end if

  if (Failed) call WarningMessage(1,'The orbitals of the transition state could not be kept for the backward leg')

else

  ! Nothing is put back unless everything that is in use now was kept

  do i=1,nFiles
    call f_Inquire(trim(Copy(i)),Kept(i))
    call f_Inquire(Current(i),Found)
    if (Found .and. (.not. Kept(i))) Failed = .true.
  end do

  call Qpg_dArray('RASSCF orbitals',Found,nCMO)
  call Qpg_dArray('IRC TS orbitals',Found_Kept,nKept)
  if ((.not. Found_Kept) .or. (Found .and. (nKept /= nCMO))) Failed = .true.
  call Any_Failed()

  if (Failed) then
    call WarningMessage(1,'The orbitals of the transition state are missing: the backward leg starts from the last orbitals')
    return
  end if

  do i=1,nFiles
    if (.not. Kept(i)) cycle
    call Fcopy(trim(Copy(i)),Current(i),iErr)
    if (iErr /= 0) Failed = .true.
  end do

  call mma_allocate(CMO,nKept,Label='CMO')
  call Get_dArray('IRC TS orbitals',CMO,nKept)
  call Put_dArray('RASSCF orbitals',CMO,nKept)
  call mma_deallocate(CMO)

  Save_Mode = ''
  call get_environment_variable('MOLCAS_SAVE',Save_Mode)
  call UpCase(Save_Mode)

  if (King() .and. (Save_Mode /= 'INCR')) then
    OutDir = ''
    call get_environment_variable('MOLCAS_OUTPUT',OutDir,length=lOut,status=iStat)
    Project = ''
    call get_environment_variable('Project',Project)
    if (len_trim(Project) == 0) Project = 'Noname'
    if ((iStat /= 0) .or. (len_trim(OutDir) == 0)) then
      Failed = .true.
    else
      if (OutDir(len_trim(OutDir):len_trim(OutDir)) == '/') OutDir(len_trim(OutDir):len_trim(OutDir)) = ' '
      do i=1,size(Output)
        if (.not. Kept(i)) cycle
        OutFile = trim(OutDir)//'/'//trim(Project)//trim(Output(i))
        inquire(file=OutFile,exist=Found)
        if (.not. Found) cycle
        call Fcopy(trim(Copy(i)),trim(OutFile),iErr)
        if (iErr /= 0) Failed = .true.
      end do
    end if
  end if
  call Any_Failed()

  if (Failed) then
    call WarningMessage(1,'Not all the orbitals of the transition state could be put back for the backward leg')
  else if (iPrint >= 2) then
    write(u6,*)
    write(u6,'(1X,A)') 'The orbitals of the transition state are put back for the backward leg'
  end if

end if

return

contains

! Failed becomes true on all the processes if it is true on any of them

subroutine Any_Failed()

  integer(kind=iwp) :: iFail

  iFail = merge(1,0,Failed)
  call GAIGOP_Scal(iFail,'max')
  Failed = (iFail /= 0)

end subroutine Any_Failed

end subroutine IRC_TS_Orb
