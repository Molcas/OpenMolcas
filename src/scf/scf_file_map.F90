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

use Prgm_File_Types, only: FileEntry, FE, BASE_WORKDIR
use Prgm_File_Groups, only: Grp_AOInts, Grp_ChoInts, Grp_EspfFiles, Grp_GeoData, Grp_MoldenFiles, Grp_Orbitals, &
                            Grp_RysFiles, Grp_ScfFiles, Grp_WfnFiles

implicit none
private
public :: ScfFileEntries

contains

function ScfFileEntries() result(A)
  type(FileEntry), allocatable :: A(:)

  A = [FE('SCFINP','$Project.Scf.Input','rw',BASE_WORKDIR), &
       Grp_AOInts(),Grp_ChoInts(),Grp_RysFiles(),Grp_Orbitals(),Grp_WfnFiles(),Grp_ScfFiles(), &
       FE('NQGRID','$Project.NqGrid','rw',BASE_WORKDIR), &
       Grp_MoldenFiles(), &
       FE('GV.off','$Project$SubProject.GV.off','rw',BASE_WORKDIR), &
       FE('GV1.off','$Project$SubProject.GV1.off','rw',BASE_WORKDIR), &
       FE('MPPROP','$Project.MpProp','rw',BASE_WORKDIR), &
       Grp_EspfFiles(),Grp_GeoData()]
end function ScfFileEntries

end module Scf_File_Map
