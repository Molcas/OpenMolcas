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

module Symmetrize_File_Map

use Prgm_File_Types, only: BASE_WORKDIR, FileEntry, MULTI_APPEND

implicit none
private
public :: SymmetrizeFileEntries

! Only the attributes that differ from the defaults are given. The defaults
! (see Prgm_File_Types) are: Multi=MULTI_NONE, Readable=.true., Writable=.true.,
! Copy=.false., Move=.false., Purge=.false., FastDir=.false., Lustre=.false.
type(FileEntry), parameter :: SymmetrizeFileEntries(6) = &
                              [FileEntry('SYMMEINP','$Project.Symmetrize.Input',BASE_WORKDIR), &
                               FileEntry('ONEINT','$Project.OneInt',BASE_WORKDIR,Multi=MULTI_APPEND), &
                               FileEntry('MSYMOUT','$Project.msym',BASE_WORKDIR,Copy=.true.), &
                               FileEntry('MSYMAORB','$Project$SubProject.MSymAOrb',BASE_WORKDIR,Copy=.true.), &
                               FileEntry('MSYMMORB','$Project$SubProject.MSymMOrb',BASE_WORKDIR,Copy=.true.), &
                               FileEntry('MSYMH5','$Project$SubProject.msym.h5',BASE_WORKDIR,Copy=.true.)]

end module Symmetrize_File_Map
