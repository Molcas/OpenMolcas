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
! program file mappings

#include "compiler_features.h"
#define MAXSTR 256

module Prgm_File_Types

use Definitions, only: iwp

implicit none
private

integer(kind=iwp), parameter, public :: BASE_TEMPLATE = 0
integer(kind=iwp), parameter, public :: BASE_WORKDIR = 1
integer(kind=iwp), parameter, public :: BASE_CURRDIR = 2
integer(kind=iwp), parameter, public :: BASE_MOLCAS = 3
integer(kind=iwp), parameter, public :: BASE_GEODIR = 4

type, public :: FileEntry
  character(len=MAXSTR) :: Filename, Shortname
  character(len=16) :: Attr
  integer(kind=iwp) :: Base = BASE_TEMPLATE
end type FileEntry

public :: FE, FoldEntries

contains

function FE(Short,File,Attr,Base) result(Entry)
  character(len=*), intent(in) :: Short, File, Attr
  integer(kind=iwp), intent(in), optional :: Base
  type(FileEntry) :: Entry
  Entry%Shortname = Short
  Entry%Filename = File
  Entry%Attr = Attr
  if (present(Base)) Entry%Base = Base
end function FE

function FindShort(Short,Table) result(Idx)
  character(len=*), intent(in) :: Short
  type(FileEntry), intent(in) :: Table(:)
  integer(kind=iwp) :: Idx
  integer(kind=iwp) :: i
  Idx = 0
  do i=1,size(Table)
    if (trim(Table(i)%Shortname) == trim(Short)) then
      Idx = i
      exit
    end if
  end do
end function FindShort

subroutine FoldEntries(Raw,Table)
  type(FileEntry), intent(in) :: Raw(:)
  type(FileEntry), allocatable, intent(out) :: Table(:)
  type(FileEntry), allocatable :: Tmp(:)
  integer(kind=iwp) :: i, j, n

  allocate(Tmp(size(Raw)))
  n = 0

  do i=1,size(Raw)
    j = FindShort(Raw(i)%Shortname,Tmp(1:n))
    if (j > 0) then
      Tmp(j) = Raw(i)
    else
      n = n+1
      Tmp(n) = Raw(i)
    end if
  end do

  allocate(Table(n))
  if (n > 0) Table = Tmp(1:n)
  deallocate(Tmp)
end subroutine FoldEntries

end module Prgm_File_Types
