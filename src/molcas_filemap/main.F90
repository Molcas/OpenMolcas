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

! Print the built-in file table of a module in the .prgm text format,
! so that pymolcas knows the executable and the files of a module before
! launching it (e.g. to distribute the input file with parnell, and to
! save, move or purge files even if the module terminates abnormally).
!
! Usage: molcas_filemap.exe MODULE

program Molcas_FileMap

use Prgm_File_Types, only: FileEntry, MaxFileEntries, BASE_WORKDIR, BASE_CURRDIR, BASE_MOLCAS, BASE_GEODIR, &
                           MULTI_APPEND, MULTI_INSERT
use Definitions, only: iwp, u0, u6

implicit none
type(FileEntry) :: Table(MaxFileEntries)
character(len=64) :: ModName
character(len=16) :: Base, Attr
logical(kind=iwp) :: IsProgram
integer(kind=iwp) :: i, nTable

if (command_argument_count() /= 1) then
  write(u0,'(A)') 'Usage: molcas_filemap.exe MODULE'
  error stop 1
end if

call get_command_argument(1,ModName)

call Prgm_GetFileTable(trim(ModName),Table,nTable,IsProgram)

if (IsProgram) write(u6,'(A)') ' (prgm) $MOLCAS/bin/'//trim(ModName)//'.exe executable'

do i=1,nTable
  select case (Table(i)%Base)
    case (BASE_WORKDIR)
      Base = '$WorkDir/'
    case (BASE_CURRDIR)
      Base = '$CurrDir/'
    case (BASE_MOLCAS)
      Base = '$MOLCAS/'
    case (BASE_GEODIR)
      Base = '$GeoDir/'
    case default
      Base = ''
  end select
  ! attributes in the .prgm letter notation understood by pymolcas
  Attr = ''
  if (Table(i)%Readable) Attr = 'r'
  if (Table(i)%Writable) then
    Attr = trim(Attr)//'w'
  else if (Table(i)%Readable) then
    Attr = trim(Attr)//'o'
  end if
  if (Table(i)%Multi == MULTI_APPEND) Attr = trim(Attr)//'*'
  if (Table(i)%Multi == MULTI_INSERT) Attr = trim(Attr)//'.'
  if (Table(i)%Save) Attr = trim(Attr)//'s'
  if (Table(i)%Move) Attr = trim(Attr)//'m'
  if (Table(i)%Purge) Attr = trim(Attr)//'p'
  if (Table(i)%FastDir) Attr = trim(Attr)//'f'
  if (Table(i)%Lustre) Attr = trim(Attr)//'l'
  write(u6,'(7A)') ' (file) ',trim(Table(i)%Shortname),' ',trim(Base),trim(Table(i)%Filename),' ',trim(Attr)
end do

end program Molcas_FileMap
