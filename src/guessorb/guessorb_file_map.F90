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

module Guessorb_File_Map

use Prgm_File_Types, only: BASE_WORKDIR, FileEntry, MULTI_APPEND
use Prgm_File_Groups, only: Grp_MoldenFiles, Grp_Orbitals, Grp_WfnFiles

implicit none
private
public :: GuessorbFileEntries

! Only the attributes that differ from the defaults are given. The defaults
! (see Prgm_File_Types) are: Multi=MULTI_NONE, Readable=.true., Writable=.true.,
! Copy=.false., Move=.false., Purge=.false., FastDir=.false., Lustre=.false.
type(FileEntry), parameter :: GuessorbFileEntries(2+size(Grp_Orbitals)+size(Grp_MoldenFiles)+size(Grp_WfnFiles)) = &
                              [FileEntry('GUESSINP','$Project.Guessorb.Input',BASE_WORKDIR,Writable=.false.), &
                               Grp_Orbitals,Grp_MoldenFiles,Grp_WfnFiles, &
                               FileEntry('ONEINT','$Project.OneInt',BASE_WORKDIR,Multi=MULTI_APPEND,Writable=.false.)]

end module Guessorb_File_Map
