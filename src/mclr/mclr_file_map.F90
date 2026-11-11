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

module Mclr_File_Map

use Prgm_File_Types, only: FileEntry, FE, BASE_WORKDIR
use Prgm_File_Groups, only: Grp_AOInts, Grp_ChoInts, Grp_EspfFiles, Grp_FreqFiles, Grp_MoldenFiles, Grp_Orbitals, &
                            Grp_RysFiles

implicit none
private
public :: MclrFileEntries

contains

function MclrFileEntries() result(A)
  type(FileEntry), allocatable :: A(:)

  A = [FE('MCLRINP','$Project.Mclr.Input','rwi',BASE_WORKDIR), &
       Grp_AOInts(),Grp_ChoInts(), &
       FE('TEMPCIV','purge.TempCiv','rw',BASE_WORKDIR), &
       FE('Temp_OutPut','purge.Temp_OutPut','rw',BASE_WORKDIR), &
       FE('MCKINT','$Project.MckInt','rw',BASE_WORKDIR), &
       FE('RESP','$Project.Resp','rw',BASE_WORKDIR), &
       FE('JOBIPH','$Project$SubProject.JobIph','rw',BASE_WORKDIR), &
       FE('TEMP0','purge.tramo','rw*p',BASE_WORKDIR), &
       FE('REORD','purge.Reord','rw',BASE_WORKDIR), &
       FE('UNSYM','$Project.UnSym','rws',BASE_WORKDIR), &
       FE('CHTA','$Project.ChTA','rw*',BASE_WORKDIR), &
       FE('CHTI','$Project.ChTI','rw*',BASE_WORKDIR), &
       FE('CHIN','$Project.ChIN','rw',BASE_WORKDIR), &
       FE('MCLRDENS','$Project.MclrDens','rwp',BASE_WORKDIR), &
       FE('QDAT','$Project.Qdat','rw*',BASE_WORKDIR), &
       FE('MOTRA','$Project.tramo','rw*',BASE_WORKDIR), &
       Grp_Orbitals(), &
       FE('LUHLF','purge.tmp00','rw*p',BASE_WORKDIR), &
       Grp_MoldenFiles(),Grp_FreqFiles(),Grp_EspfFiles(),Grp_RysFiles(), &
       FE('ROT_HAM','H0_Rotate.txt','ro',BASE_WORKDIR), &
       FE('ROT_VEC','Do_Rotate.txt','ro',BASE_WORKDIR), &
       FE('LUPT2','PT2_Lag','rw',BASE_WORKDIR), &
       FE('CASPTINP','$Project.Caspt2.Input','rwi',BASE_WORKDIR)]
end function MclrFileEntries

end module Mclr_File_Map
