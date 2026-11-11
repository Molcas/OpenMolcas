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

module Mcpdft_File_Map

use Prgm_File_Types, only: FileEntry, FE, BASE_WORKDIR
use Prgm_File_Groups, only: Grp_AOInts, Grp_ChoInts, Grp_EspfFiles, Grp_GeoData, Grp_MoldenFiles, Grp_Orbitals, &
                            Grp_RasscfFiles, Grp_RysFiles, Grp_WfnFiles

implicit none
private
public :: McpdftFileEntries

contains

function McpdftFileEntries() result(A)
  type(FileEntry), allocatable :: A(:)

  A = [FE('MCPDFINP','$Project.Mcpdft.Input','rwi',BASE_WORKDIR), &
       FE('MOLEL','$Project.MolEl.dat','rwm',BASE_WORKDIR), &
       Grp_AOInts(),Grp_ChoInts(), &
       FE('MPPROP','$Project.MpProp','rw',BASE_WORKDIR), &
       Grp_RysFiles(), &
       FE('JOBOLD','$Project$SubProject.JobOld','ro',BASE_WORKDIR), &
       FE('JOBIPH','$Project$SubProject.JobIph','ro',BASE_WORKDIR), &
       FE('VBWFN','$Project.VbWfn','rw',BASE_WORKDIR), &
       Grp_RasscfFiles(),Grp_Orbitals(),Grp_WfnFiles(), &
       FE('LPDFTDM','$Project.tdm_4_lpdft.h5','ro',BASE_WORKDIR), &
       FE('NQGRID','$Project.NqGrid','rw',BASE_WORKDIR), &
       Grp_MoldenFiles(), &
       FE('GV.off','$Project$SubProject.GV.off','rw',BASE_WORKDIR), &
       FE('GV1.off','$Project$SubProject.GV1.off','rw',BASE_WORKDIR), &
       ! VK: mcpdft.prgm.src had a block of entries prefixed with '$' that the current parser
       ! mis-parses into an inert "(file)" short name; they are effectively dead
       ! $ (file)  TRAONE  "$WorkDir/$Project."TraOne       rw*st
       ! $ (file)  FCIDMP  "$WorkDir/$Project."FciDmp       rw*sti
       ! $ (file)  FCINP  "$WorkDir/$Project."FciInp       rw*sti
       ! $ (file) ONERDM  "$WorkDir/$Project."OneRDM       rw*st
       ! $ (file) TWORDM1 "$WorkDir/$Project."TwoRDM_aaaa rw*st
       ! $ (file) TWORDM2 "$WorkDir/$Project."TwoRDM_abab rw*st
       ! $ (file) TWORDM3 "$WorkDir/$Project."TwoRDM_abba rw*st
       ! $ (file) NEWCYCLE "$CurrDir/"NEWCYCLE         rw
       Grp_EspfFiles(),Grp_GeoData(), &
       FE('ROT_HAM','H0_Rotate.txt','ro',BASE_WORKDIR), &
       FE('ROT_VEC','Do_Rotate.txt','ro',BASE_WORKDIR), &
       FE('FIN_VEC','FinRotate.txt','ro',BASE_WORKDIR)]
end function McpdftFileEntries

end module Mcpdft_File_Map
