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

module Dmrgscf_File_Map

use Prgm_File_Types, only: BASE_WORKDIR, FileEntry, MULTI_APPEND
use Prgm_File_Groups, only: Grp_AOInts, Grp_ChoInts, Grp_EspfFiles, Grp_GeoData, Grp_MoldenFiles, Grp_Orbitals, Grp_RasscfFiles, &
                            Grp_RysFiles, Grp_WfnFiles

implicit none
private
public :: DmrgscfFileEntries

! Only the attributes that differ from the defaults are given. The defaults
! (see Prgm_File_Types) are: Multi=MULTI_NONE, Readable=.true., Writable=.true.,
! Copy=.false., Move=.false., Purge=.false., FastDir=.false., Lustre=.false.
type(FileEntry), parameter :: DmrgscfFileEntries(11+size(Grp_AOInts)+size(Grp_ChoInts)+size(Grp_RysFiles) &
                                                 +size(Grp_RasscfFiles)+size(Grp_Orbitals)+size(Grp_WfnFiles) &
                                                 +size(Grp_MoldenFiles)+size(Grp_EspfFiles)+size(Grp_GeoData)) = &
                              [FileEntry('DMRGSINP','$Project.Dmrgscf.Input',BASE_WORKDIR), &
                               Grp_AOInts,Grp_ChoInts,Grp_RysFiles,Grp_RasscfFiles,Grp_Orbitals,Grp_WfnFiles, &
                               Grp_MoldenFiles,Grp_EspfFiles,Grp_GeoData, &
                               FileEntry('JOBOLD','$Project$SubProject.JobOld',BASE_WORKDIR,Writable=.false.), &
                               FileEntry('JOBIPH','$Project$SubProject.JobIph',BASE_WORKDIR), &
                               FileEntry('NQGRID','$Project.NqGrid',BASE_WORKDIR), &
                               FileEntry('GV.off','$Project$SubProject.GV.off',BASE_WORKDIR), &
                               FileEntry('GV1.off','$Project$SubProject.GV1.off',BASE_WORKDIR), &
                               FileEntry('TRAONE','$Project.TraOne',BASE_WORKDIR,Multi=MULTI_APPEND,Copy=.true.), &
                               FileEntry('FCIDMP','$Project.FciDmp',BASE_WORKDIR,Multi=MULTI_APPEND,Copy=.true.), &
                               FileEntry('RASWFN','$Project$SubProject.dmrgscf.h5',BASE_WORKDIR,Copy=.true.), &
                               FileEntry('QCMRES','$Project$SubProject.results_state',BASE_WORKDIR,Multi=MULTI_APPEND, &
                                         Copy=.true.), &
                               FileEntry('QCMCHKP','$Project$SubProject.checkpoint_state',BASE_WORKDIR,Multi=MULTI_APPEND, &
                                         Copy=.true.)]

end module Dmrgscf_File_Map
