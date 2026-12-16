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

! Defines the data types and common constants used by the built-in
! program file mappings (the mappings themselves are in filemap_util)

module Prgm_File_Types

use Definitions, only: iwp, u6

implicit none
private

! Maximum length of file names and paths handled by the file tables
integer(kind=iwp), parameter, public :: LenFileName = 256

integer(kind=iwp), parameter, public :: BASE_TEMPLATE = 0
integer(kind=iwp), parameter, public :: BASE_WORKDIR = 1
integer(kind=iwp), parameter, public :: BASE_CURRDIR = 2
integer(kind=iwp), parameter, public :: BASE_MOLCAS = 3
integer(kind=iwp), parameter, public :: BASE_GEODIR = 4

! Maximum number of entries in the file table of a module
integer(kind=iwp), parameter, public :: MaxFileEntries = 256

! How a "multi" file name is extended with the suffix following the short
! name (e.g. RASORB.1 or GEOINP01)
integer(kind=iwp), parameter, public :: MULTI_NONE = 0   ! not a multi file
integer(kind=iwp), parameter, public :: MULTI_APPEND = 1 ! suffix appended to the name ("*")
integer(kind=iwp), parameter, public :: MULTI_INSERT = 2 ! suffix inserted before the last dot (".")

! A file entry. Shortname, Filename and Base must always be given, the
! attributes have default values for a plain scratch file (read and written
! by the module, not a multi file, not saved, moved or purged by pymolcas,
! located in $WorkDir and private to each process in parallel runs).
! In the file maps only the attributes that differ from the defaults are
! given, e.g.
!   FileEntry('RASORB','$Project$SubProject.RasOrb',BASE_WORKDIR,Multi=MULTI_APPEND,Copy=.true.)
type, public :: FileEntry
  ! name used in the code, and name of the actual file
  character(len=LenFileName) :: Shortname, Filename
  ! directory the file name is relative to (BASE_*)
  integer(kind=iwp) :: Base
  ! multi file type (MULTI_*)
  integer(kind=iwp) :: Multi = MULTI_NONE
  ! the file is read and/or written (informational, not enforced)
  logical(kind=iwp) :: Readable = .true., Writable = .true.
  ! after the module, pymolcas copies (Copy) or moves (Move) the file to the
  ! output directory, or deletes it (Purge)
  logical(kind=iwp) :: Copy = .false., Move = .false., Purge = .false.
  ! the file is located in $FastDir instead of $WorkDir
  logical(kind=iwp) :: FastDir = .false.
  ! in parallel runs, the file is shared by all processes (only with MOLCAS_LUSTRE)
  logical(kind=iwp) :: Lustre = .false.
end type FileEntry

public :: FoldEntries

contains

function FindShort(Short,Table) result(Idx)
  character(len=*), intent(in) :: Short
  type(FileEntry), intent(in) :: Table(:)
  integer(kind=iwp) :: Idx
  integer(kind=iwp) :: i
  Idx = 0
  do i=1,size(Table,kind=iwp)
    if (trim(Table(i)%Shortname) == trim(Short)) then
      Idx = i
      exit
    end if
  end do
end function FindShort

! Copy the entries from Raw into Table, later entries replace earlier ones
! with the same Shortname. On output n is the number of entries in Table.
subroutine FoldEntries(Raw,Table,n)
  type(FileEntry), intent(in) :: Raw(:)
  type(FileEntry), intent(inout) :: Table(:)
  integer(kind=iwp), intent(out) :: n
  integer(kind=iwp) :: i, j

  n = 0
  do i=1,size(Raw,kind=iwp)
    j = FindShort(Raw(i)%Shortname,Table(1:n))
    if (j > 0) then
      Table(j) = Raw(i)
    else
      n = n+1
      if (n > size(Table,kind=iwp)) then
        write(u6,'(A)') 'FoldEntries: too many file entries, increase MaxFileEntries'
        call Abend()
      end if
      Table(n) = Raw(i)
    end if
  end do
end subroutine FoldEntries

end module Prgm_File_Types
