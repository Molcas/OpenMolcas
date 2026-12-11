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

subroutine SubWorkDir()

use subdirs, only: f_setsubdir, NewWorkDir, OldWorkDir, Sub
use filesystem, only: chdir_, getcwd_, mkdir_
use Definitions, only: iwp

implicit none
integer(kind=iwp) :: i, iErr, Length
integer(kind=iwp), parameter :: nFiles = 23
logical(kind=iwp) :: Found
character(len=1024) :: Names(nFiles), NewFile(nFiles), OldFile(nFiles)

! Define name of subdirectory and files that must be copied over
Sub = 'NG'
Names(:) = [character(len=len(Names,kind=iwp)) :: 'RUNFILE', &
                                                  'SEWARINP', &
                                                  'SCFINP', &
                                                  'RASSCINP', &
                                                  'CASPTINP', &
                                                  'MBPT2INP', &
                                                  'RASSIINP', &
                                                  'MOTRAINP', &
                                                  'CCSDTINP', &
                                                  'CHCCINP', &
                                                  'CHT3INP', &
                                                  'ESPFINP', &
                                                  'FFPTINP', &
                                                  'FALSEINP', &
                                                  'JOBIPH', &
                                                  'ESPF.SAV', &
                                                  'TINKER.XYZ', &
                                                  'TINKER.KEY', &
                                                  'MCPDFINP', &
                                                  'CHEMNATFIE', &
                                                  'CHEMCANFIE', &
                                                  'CHEMNATMPS0', &
                                                  'CHEMCANMPS0']

! Get real filenames to copy
do i=1,nFiles
  call prgmtranslate(Names(i),OldFile(i),Length)
end do

! Create the new directory and switch to it
call getcwd_(OldWorkDir)
NewWorkDir = trim(OldWorkDir)//'/'//trim(Sub)
call mkdir_(NewWorkDir)
call chdir_(NewWorkDir)
call f_setsubdir(Sub)

! Get real target filenames
do i=1,nFiles
  call prgmtranslate(Names(i),NewFile(i),Length)
  ! ESPF.SAV is copied to ESPF.DATA
  if (Names(i) == 'ESPF.SAV') call prgmtranslate('ESPF.DATA',NewFile(i),Length)
end do

! Copy the files from the old directory to the new
do i=1,nFiles
  call f_inquire(OldFile(i),Found)
  if (Found) call fcopy(OldFile(i),NewFile(i),iErr)
end do

! The INPORB file is special...
call f_inquire('../INPORB',Found)
if (Found) call fcopy('../INPORB','./INPORB',iErr)

end subroutine SubWorkDir
