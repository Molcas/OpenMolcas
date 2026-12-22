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

module Wfa_File_Map

use Prgm_File_Types, only: BASE_WORKDIR, FileEntry
use Prgm_File_Groups, only: Grp_WfnFiles

implicit none
private
public :: WfaFileEntries

! Only the attributes that differ from the defaults are given. The defaults
! (see Prgm_File_Types) are: Multi=MULTI_NONE, Readable=.true., Writable=.true.,
! Copy=.false., Move=.false., Purge=.false., FastDir=.false., Lustre=.false.
type(FileEntry), parameter :: WfaFileEntries(1+size(Grp_WfnFiles)) = &
                              [FileEntry('WFAINP','$Project.Wfa.Input',BASE_WORKDIR), &
                               Grp_WfnFiles]

end module Wfa_File_Map
