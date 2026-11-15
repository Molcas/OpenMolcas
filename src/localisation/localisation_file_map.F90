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

module Localisation_File_Map

use Prgm_File_Types, only: FileEntry, BASE_WORKDIR, MULTI_APPEND
use Prgm_File_Groups, only: Grp_ChoInts, Grp_MoldenFiles, Grp_Orbitals, Grp_WfnFiles

implicit none
private
public :: LocalisationFileEntries

! Only the attributes that differ from the defaults are given. The defaults
! (see Prgm_File_Types) are: Multi=MULTI_NONE, Readable=.true., Writable=.true.,
! Copy=.false., Move=.false., Purge=.false., FastDir=.false., Lustre=.false.
type(FileEntry), parameter :: LocalisationFileEntries(2+size(Grp_Orbitals)+size(Grp_WfnFiles)+size(Grp_MoldenFiles) &
                                                      +size(Grp_ChoInts)) = &
                              [FileEntry('LOCALINP','$Project.Localisation.Input',BASE_WORKDIR,Writable=.false.), &
                               FileEntry('ONEINT','$Project.OneInt',BASE_WORKDIR,Multi=MULTI_APPEND,Writable=.false.), &
                               Grp_Orbitals,Grp_WfnFiles,Grp_MoldenFiles,Grp_ChoInts]

end module Localisation_File_Map
