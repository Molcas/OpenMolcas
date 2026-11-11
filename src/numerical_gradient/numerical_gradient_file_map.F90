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

module NumericalGradient_File_Map

use Prgm_File_Types, only: FileEntry, FE, BASE_WORKDIR
use Prgm_File_Groups, only: Grp_AOInts, Grp_ChemPS2Files, Grp_ChoInts, Grp_ChoTmpFiles, Grp_DkhFiles, Grp_EspfFiles, &
                            Grp_GradFiles, Grp_MoldenFiles, Grp_Orbitals, Grp_RasscfFiles, Grp_RysFiles, Grp_ScfFiles, &
                            Grp_SewInts, Grp_SlapafFiles

implicit none
private
public :: NumericalGradientFileEntries

contains

function NumericalGradientFileEntries() result(A)
  type(FileEntry), allocatable :: A(:)

  A = [FE('NUMERINP','$Project.Num_grad.Input','rwi',BASE_WORKDIR), &
       Grp_AOInts(),Grp_ChoInts(),Grp_ChoTmpFiles(), &
       FE('Temp_OutPut','purge.Temp_OutPut','rw',BASE_WORKDIR), &
       FE('SEWARINP','$Project.Seward.Input','rwi',BASE_WORKDIR), &
       FE('SCFINP','$Project.Scf.Input','rwi',BASE_WORKDIR), &
       FE('RASSCINP','$Project.Rasscf.Input','rwi',BASE_WORKDIR), &
       FE('MCPDFINP','$Project.Mcpdft.Input','rwi',BASE_WORKDIR), &
       FE('CASPTINP','$Project.Caspt2.Input','rwi',BASE_WORKDIR), &
       FE('MBPT2INP','$Project.Mbpt2.Input','rwi',BASE_WORKDIR), &
       FE('RASSIINP','$Project.Rassi.Input','rwi',BASE_WORKDIR), &
       FE('MOTRAINP','$Project.Motra.Input','rwi',BASE_WORKDIR), &
       FE('CCSDTINP','$Project.Ccsdt.Input','rwi',BASE_WORKDIR), &
       FE('CHCCINP','$Project.Chcc.Input','rwi',BASE_WORKDIR), &
       FE('CHT3INP','$Project.Cht3.Input','rwi',BASE_WORKDIR), &
       FE('ESPFINP','$Project.Espf.Input','rwi',BASE_WORKDIR), &
       FE('FFPTINP','$Project.Ffpt.Input','rwi',BASE_WORKDIR), &
       FE('FALSEINP','$Project.False.Input','rwi',BASE_WORKDIR), &
       Grp_SewInts(),Grp_RysFiles(),Grp_ScfFiles(), &
       FE('JOBOLD','$Project$SubProject.JobOld','ro',BASE_WORKDIR), &
       FE('JOBIPH','$Project$SubProject.JobIph','rw',BASE_WORKDIR), &
       FE('JOBMIX','$Project$SubProject.JobMix','ro',BASE_WORKDIR), &
       FE('VBWFN','$Project.VbWfn','rw',BASE_WORKDIR), &
       Grp_RasscfFiles(),Grp_MoldenFiles(),Grp_Orbitals(), &
       FE('GV.off','$Project.GV.off','rw',BASE_WORKDIR), &
       FE('GV1.off','$Project.GV1.off','rw',BASE_WORKDIR), &
       FE('LUCIEX','purge.tmp007','rwp',BASE_WORKDIR), &
       FE('MOLONE','purge.tmp009','rwp',BASE_WORKDIR), &
       FE('LUHLF','purge.tmp00','rw*p',BASE_WORKDIR), &
       FE('MOLINT','purge.tmp004','rw*p',BASE_WORKDIR), &
       Grp_GradFiles(),Grp_EspfFiles(), &
       FE('ESPF.SAV','$Project.Espf.Save','rw',BASE_WORKDIR), &
       Grp_SlapafFiles(), &
       FE('UDC.NG','$Project.Udc.NG','rw',BASE_WORKDIR), &
       Grp_DkhFiles(), &
       FE('DEVNULL','purge.devnull','rwp',BASE_WORKDIR), &
       FE('DEVSTDOUT','stdout','rw',BASE_WORKDIR), &
       Grp_ChemPS2Files()]
end function NumericalGradientFileEntries

end module NumericalGradient_File_Map
