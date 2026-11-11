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

! Entry point used by the generic file handling in io_util (prgm.F90) to
! get the built-in file table of a module, so that io_util does not
! depend on the module-specific file maps.
! On output Table(1:nTable) contains the entries, and IsProgram is .false.
! if ModName is not a program (only the global entries are returned then).

subroutine Prgm_GetFileTable(ModName,Table,nTable,IsProgram)

use Prgm_File_Types, only: FileEntry, MaxFileEntries
use Prgm_Files, only: InitDefaultFileTable
use Definitions, only: iwp

implicit none
character(len=*), intent(in) :: ModName
type(FileEntry), intent(inout) :: Table(MaxFileEntries)
integer(kind=iwp), intent(out) :: nTable
logical(kind=iwp), intent(out) :: IsProgram

call InitDefaultFileTable(ModName,Table,nTable,IsProgram)

end subroutine Prgm_GetFileTable
