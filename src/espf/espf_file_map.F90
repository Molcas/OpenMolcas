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

module Espf_File_Map

use Prgm_File_Types, only: FileEntry, BASE_WORKDIR, MULTI_NONE, MULTI_APPEND
use Prgm_File_Groups, only: Grp_EspfFiles, Grp_RysFiles

implicit none
private
public :: EspfFileEntries

type(FileEntry), parameter :: EspfFileEntries(3+size(Grp_EspfFiles)+size(Grp_RysFiles)) = &
  [FileEntry('ESPFINP','$Project.Espf.Input',BASE_WORKDIR,Multi=MULTI_NONE, &
             Readable=.true.,Writable=.true.,Save=.false.,Move=.false.,Purge=.false.,FastDir=.false.,Lustre=.false.), &
   FileEntry('SEWARINP','$Project.Seward.Input',BASE_WORKDIR,Multi=MULTI_NONE, &
             Readable=.true.,Writable=.false.,Save=.false.,Move=.false.,Purge=.false.,FastDir=.false.,Lustre=.false.), &
   FileEntry('ONEINT','$Project.OneInt',BASE_WORKDIR,Multi=MULTI_APPEND, &
             Readable=.true.,Writable=.true.,Save=.false.,Move=.false.,Purge=.false.,FastDir=.false.,Lustre=.false.), &
   Grp_EspfFiles,Grp_RysFiles]

end module Espf_File_Map
