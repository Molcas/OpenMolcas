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

module Rasscf_File_Map

use Prgm_File_Types, only: FileEntry, FE, BASE_WORKDIR
use Prgm_File_Groups, only: Grp_AOInts, Grp_ChemPS2Files, Grp_ChoInts, Grp_EspfFiles, Grp_GeoData, Grp_MoldenFiles, &
                            Grp_Orbitals, Grp_RasscfFiles, Grp_RysFiles, Grp_WfnFiles

implicit none
private
public :: RasscfFileEntries

contains

function RasscfFileEntries() result(A)
  type(FileEntry), allocatable :: A(:)

  A = [FE('RASSCINP','$Project.Rasscf.Input','rwi',BASE_WORKDIR), &
       Grp_AOInts(),Grp_ChoInts(), &
       FE('MPPROP','$Project.MpProp','rw',BASE_WORKDIR), &
       Grp_RysFiles(), &
       FE('JOBOLD','$Project$SubProject.JobOld','ro',BASE_WORKDIR), &
       FE('JOBIPH','$Project$SubProject.JobIph','rw',BASE_WORKDIR), &
       FE('VBWFN','$Project.VbWfn','rw',BASE_WORKDIR), &
       Grp_RasscfFiles(),Grp_Orbitals(),Grp_WfnFiles(), &
       FE('LPDFTDM','$Project.tdm_4_lpdft.h5','rws',BASE_WORKDIR), &
       FE('NQGRID','$Project.NqGrid','rw',BASE_WORKDIR), &
       Grp_MoldenFiles(), &
       FE('GV.off','$Project$SubProject.GV.off','rw',BASE_WORKDIR), &
       FE('GV1.off','$Project$SubProject.GV1.off','rw',BASE_WORKDIR), &
       FE('TRAONE','$Project.TraOne','rw*st',BASE_WORKDIR), &
       FE('FCIDUMP','$Project.FciDmp','rwst',BASE_WORKDIR), &
       FE('H5FCIDUMP','$Project.FciDmp.h5','rws',BASE_WORKDIR), &
       FE('FORT55','fort.55','rws',BASE_WORKDIR), &
       FE('FCINP','$Project.FciInp','rwst',BASE_WORKDIR), &
       Grp_ChemPS2Files(),Grp_EspfFiles(),Grp_GeoData(), &
       FE('ROT_HAM','H0_Rotate.txt','rw',BASE_WORKDIR), &
       FE('ROT_VEC','Do_Rotate.txt','ro',BASE_WORKDIR), &
       FE('ROT_HAM0','H0_Rotate0.txt','ro',BASE_WORKDIR), &
       FE('ROT_VEC0','Do_Rotate0.txt','ro',BASE_WORKDIR), &
       FE('VECDET','$Project$SubProject.VecDet','rw*st',BASE_WORKDIR), &
       FE('LUPT2GRD','PT2GRD','rw*p',BASE_WORKDIR)]
end function RasscfFileEntries

end module Rasscf_File_Map
