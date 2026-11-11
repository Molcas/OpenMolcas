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

use Prgm_File_Types, only: FileEntry, FE, BASE_WORKDIR
use Prgm_File_Groups, only: Grp_AOInts, Grp_ChoInts, Grp_EspfFiles, Grp_GeoData, Grp_MoldenFiles, Grp_Orbitals, &
                            Grp_RasscfFiles, Grp_RysFiles, Grp_WfnFiles

implicit none
private
public :: DmrgscfFileEntries

contains

function DmrgscfFileEntries() result(A)
  type(FileEntry), allocatable :: A(:)

      A = [FE('DMRGSINP','$Project.Dmrgscf.Input','rwi',BASE_WORKDIR), &
           Grp_AOInts(),Grp_ChoInts(),Grp_RysFiles(),Grp_RasscfFiles(),Grp_Orbitals(),Grp_WfnFiles(), &
           Grp_MoldenFiles(),Grp_EspfFiles(),Grp_GeoData(), &
           FE('JOBOLD','$Project$SubProject.JobOld','ro',BASE_WORKDIR), &
           FE('JOBIPH','$Project$SubProject.JobIph','rw',BASE_WORKDIR), &
           FE('NQGRID','$Project.NqGrid','rw',BASE_WORKDIR), &
           FE('GV.off','$Project$SubProject.GV.off','rw',BASE_WORKDIR), &
           FE('GV1.off','$Project$SubProject.GV1.off','rw',BASE_WORKDIR), &
           FE('TRAONE','$Project.TraOne','rw*st',BASE_WORKDIR), &
           FE('FCIDMP','$Project.FciDmp','rw*sti',BASE_WORKDIR), &
           FE('RASWFN','$Project$SubProject.dmrgscf.h5','rws',BASE_WORKDIR), &
           FE('QCMRES','$Project$SubProject.results_state','rws*',BASE_WORKDIR), &
           FE('QCMCHKP','$Project$SubProject.checkpoint_state','rws*',BASE_WORKDIR)]
end function DmrgscfFileEntries

end module Dmrgscf_File_Map
