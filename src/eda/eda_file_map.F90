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

module Eda_File_Map

use Prgm_File_Types, only: FileEntry, BASE_WORKDIR, MULTI_APPEND
use Prgm_File_Groups, only: Grp_AOInts, Grp_Orbitals

implicit none
private
public :: EdaFileEntries

! Only the attributes that differ from the defaults are given. The defaults
! (see Prgm_File_Types) are: Multi=MULTI_NONE, Readable=.true., Writable=.true.,
! Copy=.false., Move=.false., Purge=.false., FastDir=.false., Lustre=.false.
type(FileEntry), parameter :: EdaFileEntries(3+size(Grp_AOInts)+size(Grp_Orbitals)) = &
                              [FileEntry('EDAINP','$Project.Eda.Input',BASE_WORKDIR), &
                               Grp_AOInts,Grp_Orbitals, &
                               FileEntry('EDAFRG','$Project.EdaFrag',BASE_WORKDIR,Multi=MULTI_APPEND,Writable=.false.), &
                               FileEntry('EDAFR','$Project.EdaFrag',BASE_WORKDIR,Multi=MULTI_APPEND,Writable=.false.)]

end module Eda_File_Map
