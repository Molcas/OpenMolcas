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

module Scf_File_Map

use Prgm_File_Types, only: FileEntry, BASE_WORKDIR
use Prgm_File_Groups, only: Grp_AOInts, Grp_ChoInts, Grp_EspfFiles, Grp_GeoData, Grp_MoldenFiles, Grp_Orbitals, &
                            Grp_RysFiles, Grp_ScfFiles, Grp_WfnFiles

implicit none
private
public :: ScfFileEntries

! Only the attributes that differ from the defaults are given. The defaults
! (see Prgm_File_Types) are: Multi=MULTI_NONE, Readable=.true., Writable=.true.,
! Copy=.false., Move=.false., Purge=.false., FastDir=.false., Lustre=.false.
type(FileEntry), parameter :: ScfFileEntries(5+size(Grp_AOInts)+size(Grp_ChoInts)+size(Grp_RysFiles) &
                                             +size(Grp_Orbitals)+size(Grp_WfnFiles)+size(Grp_ScfFiles) &
                                             +size(Grp_MoldenFiles)+size(Grp_EspfFiles)+size(Grp_GeoData)) = &
                              [FileEntry('SCFINP','$Project.Scf.Input',BASE_WORKDIR), &
                               Grp_AOInts,Grp_ChoInts,Grp_RysFiles,Grp_Orbitals,Grp_WfnFiles,Grp_ScfFiles, &
                               FileEntry('NQGRID','$Project.NqGrid',BASE_WORKDIR), &
                               Grp_MoldenFiles, &
                               FileEntry('GV.off','$Project$SubProject.GV.off',BASE_WORKDIR), &
                               FileEntry('GV1.off','$Project$SubProject.GV1.off',BASE_WORKDIR), &
                               FileEntry('MPPROP','$Project.MpProp',BASE_WORKDIR), &
                               Grp_EspfFiles,Grp_GeoData]

end module Scf_File_Map
