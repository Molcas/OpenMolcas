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

module Loprop_File_Map

use Prgm_File_Types, only: FileEntry, FE, BASE_WORKDIR
use Prgm_File_Groups, only: Grp_AOInts, Grp_ChoInts, Grp_ChoTmpFiles, Grp_MoldenFiles, Grp_Orbitals, Grp_RasscfFiles, &
                            Grp_RysFiles, Grp_ScfFiles

implicit none
private
public :: LopropFileEntries

contains

function LopropFileEntries() result(A)
  type(FileEntry), allocatable :: A(:)

  A = [FE('LOPROINP','$Project.Loprop.Input','rwi',BASE_WORKDIR), &
       Grp_AOInts(),Grp_ChoInts(),Grp_ChoTmpFiles(),Grp_Orbitals(), &
       FE('SCFINP','$Project.Scf.Input','roi',BASE_WORKDIR), &
       FE('RASSCINP','$Project.Rasscf.Input','roi',BASE_WORKDIR), &
       FE('RASSCF.INPUT','$Project.Rasscf.Input','ro',BASE_WORKDIR), &
       FE('CASPTINP','$Project.Caspt2.Input','roi',BASE_WORKDIR), &
       FE('MPPROP','$Project.MpProp','rw',BASE_WORKDIR), &
       FE('ONEINTP','$Project.OneIntP','ro*',BASE_WORKDIR), &
       FE('USERDEN','$Project.UserDen','ro',BASE_WORKDIR), &
       FE('USERDEN1','$Project.UserDen1','ro',BASE_WORKDIR), &
       FE('USERDEN2','$Project.UserDen2','ro',BASE_WORKDIR), &
       FE('USERDEN3','$Project.UserDen3','ro',BASE_WORKDIR), &
       FE('USERDEN4','$Project.UserDen4','ro',BASE_WORKDIR), &
       FE('USERDEN5','$Project.UserDen5','ro',BASE_WORKDIR), &
       FE('USERDEN6','$Project.UserDen6','ro',BASE_WORKDIR), &
       FE('PRDEN','$Project.PrDen','rw',BASE_WORKDIR), &
       FE('SUBDEN','$Project.SubDen','ro',BASE_WORKDIR), &
       FE('TOFILE','$Project.ToFile','ro',BASE_WORKDIR), &
       Grp_RysFiles(),Grp_ScfFiles(), &
       FE('NQGRID','$Project.NqGrid','rw',BASE_WORKDIR), &
       Grp_MoldenFiles(), &
       FE('GV.off','$Project.GV.off','rw',BASE_WORKDIR), &
       FE('GV1.off','$Project.GV1.off','rw',BASE_WORKDIR), &
       FE('JOBOLD','$Project$Project.JobOld','ro',BASE_WORKDIR), &
       FE('JOBIPH','$Project$Project.JobIph','rw',BASE_WORKDIR), &
       FE('VBWFN','$Project.VbWfn','rw',BASE_WORKDIR), &
       Grp_RasscfFiles(), &
       FE('JOBMIX','$Project$Project.JobMix','ro',BASE_WORKDIR), &
       FE('LUCIEX','purge.tmp007','rwp',BASE_WORKDIR), &
       FE('MOLONE','purge.tmp009','rwp',BASE_WORKDIR), &
       FE('LUHLF1','purge.tmp001','rw*p',BASE_WORKDIR), &
       FE('LUHLF2','purge.tmp002','rw*p',BASE_WORKDIR), &
       FE('LUHLF3','purge.tmp003','rw*p',BASE_WORKDIR), &
       FE('MOLINT','purge.tmp004','rw*p',BASE_WORKDIR), &
       FE('DIFFPR','$Project.DiffPr','rw',BASE_WORKDIR)]
end function LopropFileEntries

end module Loprop_File_Map
