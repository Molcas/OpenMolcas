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

module Caspt2_File_Map

use Prgm_File_Types, only: FileEntry, FE, BASE_WORKDIR
use Prgm_File_Groups, only: Grp_AOInts, Grp_ChoInts, Grp_EspfFiles, Grp_GeoData, Grp_MoldenFiles, Grp_Orbitals, &
                            Grp_RysFiles, Grp_WfnFiles

implicit none
private
public :: Caspt2FileEntries

contains

function Caspt2FileEntries() result(A)
  type(FileEntry), allocatable :: A(:)

      A = [FE('CASPTINP','$Project.Caspt2.Input','roi',BASE_WORKDIR), &
           Grp_AOInts(),Grp_ChoInts(),Grp_Orbitals(),Grp_WfnFiles(), &
           FE('MPPROP','$Project.MpProp','rw',BASE_WORKDIR), &
           FE('JOBIPH','$Project$SubProject.JobIph','ro',BASE_WORKDIR), &
           FE('JOBMIX','$Project$SubProject.JobMix','ro',BASE_WORKDIR), &
           FE('LUHLF1','purge.hlf1','rw*p',BASE_WORKDIR), &
           FE('LUHLF2','purge.hlf2','rw*p',BASE_WORKDIR), &
           FE('LUHLF3','purge.hlf3','rw*p',BASE_WORKDIR), &
           FE('MOLINT','purge.molint','rw*p',BASE_WORKDIR), &
           FE('DRARR','purge.drarr','rw*p',BASE_WORKDIR), &
           FE('DRARRT','purge.drarrt','rw*p',BASE_WORKDIR), &
           FE('LUDMAT','purge.dmat','rw*p',BASE_WORKDIR), &
           FE('LUCIEX','purge.ciex','rwp',BASE_WORKDIR), &
           FE('LUSOLV','purge.solv','rw*p',BASE_WORKDIR), &
           FE('MOLONE','purge.molone','rwp',BASE_WORKDIR), &
           FE('LUSBT','purge.sbt','rw*p',BASE_WORKDIR), &
           FE('RHS_01','purge.rhs01','rw*p',BASE_WORKDIR), &
           FE('RHS_02','purge.rhs02','rw*p',BASE_WORKDIR), &
           FE('RHS_03','purge.rhs03','rw*p',BASE_WORKDIR), &
           FE('RHS_04','purge.rhs04','rw*p',BASE_WORKDIR), &
           FE('RHS_05','purge.rhs05','rw*p',BASE_WORKDIR), &
           FE('RHS_06','purge.rhs06','rw*p',BASE_WORKDIR), &
           FE('RHS_07','purge.rhs07','rw*p',BASE_WORKDIR), &
           FE('RHS_08','purge.rhs08','rw*p',BASE_WORKDIR), &
           FE('LUPT2','PT2_Lag','rw',BASE_WORKDIR), &
           FE('LUAPT2','A_PT2','rw',BASE_WORKDIR), &
           FE('LUGAMMA','GAMMA','rw',BASE_WORKDIR), &
           FE('LUCMOPT2','CMOPT2','rw',BASE_WORKDIR), &
           FE('LUSTD','purge.std','rw*p',BASE_WORKDIR), &
           FE('LUPT2GRD','PT2GRD','rw*',BASE_WORKDIR), &
           Grp_MoldenFiles(),Grp_EspfFiles(),Grp_RysFiles(),Grp_GeoData()]
end function Caspt2FileEntries

end module Caspt2_File_Map
