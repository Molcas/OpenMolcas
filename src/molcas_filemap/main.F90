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
! Copyright (C) 2026, Vladislav Kochetov                               *
!***********************************************************************

program Molcas_FileMap

use Definitions, only: iwp
use iso_c_binding, only: c_char, c_int, c_null_char
use Prgm_Files, only: FileEntry, GetFileEntry

implicit none

interface
  subroutine EmitFileEntry(Base,Filename,Found) &
      bind(C,name='molcas_emit_file_entry')
    import c_char, c_int
    integer(c_int), value, intent(in) :: Base, Found
    character(kind=c_char), intent(in) :: Filename(*)
  end subroutine EmitFileEntry

  subroutine FileMapUsageError() bind(C,name='molcas_filemap_usage_error')
  end subroutine FileMapUsageError
end interface

integer(kind=iwp), parameter :: CFilenameLen = 257
type(FileEntry) :: Entry
character(len=64) :: ModName, ShortName
character(kind=c_char) :: CFilename(CFilenameLen)
logical :: Found
integer(kind=iwp) :: i, n

if (command_argument_count() /= 2) call FileMapUsageError()

call get_command_argument(1,ModName)
call get_command_argument(2,ShortName)

call GetFileEntry(trim(ModName),trim(ShortName),Entry,Found)

CFilename = c_null_char

if (Found) then
  n = min(len_trim(Entry%Filename),CFilenameLen-1)
  do i=1,n
    CFilename(i) = Entry%Filename(i:i)
  end do
  call EmitFileEntry(int(Entry%Base,kind=c_int),CFilename,1_c_int)
else
  call EmitFileEntry(0_c_int,CFilename,0_c_int)
end if

end program Molcas_FileMap