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

use Prgm_File_Types, only: FileEntry, BASE_WORKDIR, MULTI_NONE, MULTI_APPEND
use Prgm_File_Groups, only: Grp_AOInts, Grp_ChemPS2Files, Grp_ChoInts, Grp_ChoTmpFiles, Grp_DkhFiles, Grp_EspfFiles, &
                            Grp_GradFiles, Grp_MoldenFiles, Grp_Orbitals, Grp_RasscfFiles, Grp_RysFiles, Grp_ScfFiles, &
                            Grp_SewInts, Grp_SlapafFiles

implicit none
private
public :: NumericalGradientFileEntries

type(FileEntry), parameter :: NumericalGradientFileEntries(30+size(Grp_AOInts)+size(Grp_ChoInts)+size(Grp_ChoTmpFiles) &
                                                           +size(Grp_SewInts)+size(Grp_RysFiles)+size(Grp_ScfFiles) &
                                                           +size(Grp_RasscfFiles)+size(Grp_MoldenFiles) &
                                                           +size(Grp_Orbitals)+size(Grp_GradFiles)+size(Grp_EspfFiles) &
                                                           +size(Grp_SlapafFiles)+size(Grp_DkhFiles) &
                                                           +size(Grp_ChemPS2Files)) = &
  [FileEntry('NUMERINP','$Project.Num_grad.Input',BASE_WORKDIR,Multi=MULTI_NONE, &
             Readable=.true.,Writable=.true.,Save=.false.,Move=.false.,Purge=.false.,FastDir=.false.,Lustre=.false.), &
   Grp_AOInts,Grp_ChoInts,Grp_ChoTmpFiles, &
   FileEntry('Temp_OutPut','purge.Temp_OutPut',BASE_WORKDIR,Multi=MULTI_NONE, &
             Readable=.true.,Writable=.true.,Save=.false.,Move=.false.,Purge=.false.,FastDir=.false.,Lustre=.false.), &
   FileEntry('SEWARINP','$Project.Seward.Input',BASE_WORKDIR,Multi=MULTI_NONE, &
             Readable=.true.,Writable=.true.,Save=.false.,Move=.false.,Purge=.false.,FastDir=.false.,Lustre=.false.), &
   FileEntry('SCFINP','$Project.Scf.Input',BASE_WORKDIR,Multi=MULTI_NONE, &
             Readable=.true.,Writable=.true.,Save=.false.,Move=.false.,Purge=.false.,FastDir=.false.,Lustre=.false.), &
   FileEntry('RASSCINP','$Project.Rasscf.Input',BASE_WORKDIR,Multi=MULTI_NONE, &
             Readable=.true.,Writable=.true.,Save=.false.,Move=.false.,Purge=.false.,FastDir=.false.,Lustre=.false.), &
   FileEntry('MCPDFINP','$Project.Mcpdft.Input',BASE_WORKDIR,Multi=MULTI_NONE, &
             Readable=.true.,Writable=.true.,Save=.false.,Move=.false.,Purge=.false.,FastDir=.false.,Lustre=.false.), &
   FileEntry('CASPTINP','$Project.Caspt2.Input',BASE_WORKDIR,Multi=MULTI_NONE, &
             Readable=.true.,Writable=.true.,Save=.false.,Move=.false.,Purge=.false.,FastDir=.false.,Lustre=.false.), &
   FileEntry('MBPT2INP','$Project.Mbpt2.Input',BASE_WORKDIR,Multi=MULTI_NONE, &
             Readable=.true.,Writable=.true.,Save=.false.,Move=.false.,Purge=.false.,FastDir=.false.,Lustre=.false.), &
   FileEntry('RASSIINP','$Project.Rassi.Input',BASE_WORKDIR,Multi=MULTI_NONE, &
             Readable=.true.,Writable=.true.,Save=.false.,Move=.false.,Purge=.false.,FastDir=.false.,Lustre=.false.), &
   FileEntry('MOTRAINP','$Project.Motra.Input',BASE_WORKDIR,Multi=MULTI_NONE, &
             Readable=.true.,Writable=.true.,Save=.false.,Move=.false.,Purge=.false.,FastDir=.false.,Lustre=.false.), &
   FileEntry('CCSDTINP','$Project.Ccsdt.Input',BASE_WORKDIR,Multi=MULTI_NONE, &
             Readable=.true.,Writable=.true.,Save=.false.,Move=.false.,Purge=.false.,FastDir=.false.,Lustre=.false.), &
   FileEntry('CHCCINP','$Project.Chcc.Input',BASE_WORKDIR,Multi=MULTI_NONE, &
             Readable=.true.,Writable=.true.,Save=.false.,Move=.false.,Purge=.false.,FastDir=.false.,Lustre=.false.), &
   FileEntry('CHT3INP','$Project.Cht3.Input',BASE_WORKDIR,Multi=MULTI_NONE, &
             Readable=.true.,Writable=.true.,Save=.false.,Move=.false.,Purge=.false.,FastDir=.false.,Lustre=.false.), &
   FileEntry('ESPFINP','$Project.Espf.Input',BASE_WORKDIR,Multi=MULTI_NONE, &
             Readable=.true.,Writable=.true.,Save=.false.,Move=.false.,Purge=.false.,FastDir=.false.,Lustre=.false.), &
   FileEntry('FFPTINP','$Project.Ffpt.Input',BASE_WORKDIR,Multi=MULTI_NONE, &
             Readable=.true.,Writable=.true.,Save=.false.,Move=.false.,Purge=.false.,FastDir=.false.,Lustre=.false.), &
   FileEntry('FALSEINP','$Project.False.Input',BASE_WORKDIR,Multi=MULTI_NONE, &
             Readable=.true.,Writable=.true.,Save=.false.,Move=.false.,Purge=.false.,FastDir=.false.,Lustre=.false.), &
   Grp_SewInts,Grp_RysFiles,Grp_ScfFiles, &
   FileEntry('JOBOLD','$Project$SubProject.JobOld',BASE_WORKDIR,Multi=MULTI_NONE, &
             Readable=.true.,Writable=.false.,Save=.false.,Move=.false.,Purge=.false.,FastDir=.false.,Lustre=.false.), &
   FileEntry('JOBIPH','$Project$SubProject.JobIph',BASE_WORKDIR,Multi=MULTI_NONE, &
             Readable=.true.,Writable=.true.,Save=.false.,Move=.false.,Purge=.false.,FastDir=.false.,Lustre=.false.), &
   FileEntry('JOBMIX','$Project$SubProject.JobMix',BASE_WORKDIR,Multi=MULTI_NONE, &
             Readable=.true.,Writable=.false.,Save=.false.,Move=.false.,Purge=.false.,FastDir=.false.,Lustre=.false.), &
   FileEntry('VBWFN','$Project.VbWfn',BASE_WORKDIR,Multi=MULTI_NONE, &
             Readable=.true.,Writable=.true.,Save=.false.,Move=.false.,Purge=.false.,FastDir=.false.,Lustre=.false.), &
   Grp_RasscfFiles,Grp_MoldenFiles,Grp_Orbitals, &
   FileEntry('GV.off','$Project.GV.off',BASE_WORKDIR,Multi=MULTI_NONE, &
             Readable=.true.,Writable=.true.,Save=.false.,Move=.false.,Purge=.false.,FastDir=.false.,Lustre=.false.), &
   FileEntry('GV1.off','$Project.GV1.off',BASE_WORKDIR,Multi=MULTI_NONE, &
             Readable=.true.,Writable=.true.,Save=.false.,Move=.false.,Purge=.false.,FastDir=.false.,Lustre=.false.), &
   FileEntry('LUCIEX','purge.tmp007',BASE_WORKDIR,Multi=MULTI_NONE, &
             Readable=.true.,Writable=.true.,Save=.false.,Move=.false.,Purge=.true.,FastDir=.false.,Lustre=.false.), &
   FileEntry('MOLONE','purge.tmp009',BASE_WORKDIR,Multi=MULTI_NONE, &
             Readable=.true.,Writable=.true.,Save=.false.,Move=.false.,Purge=.true.,FastDir=.false.,Lustre=.false.), &
   FileEntry('LUHLF','purge.tmp00',BASE_WORKDIR,Multi=MULTI_APPEND, &
             Readable=.true.,Writable=.true.,Save=.false.,Move=.false.,Purge=.true.,FastDir=.false.,Lustre=.false.), &
   FileEntry('MOLINT','purge.tmp004',BASE_WORKDIR,Multi=MULTI_APPEND, &
             Readable=.true.,Writable=.true.,Save=.false.,Move=.false.,Purge=.true.,FastDir=.false.,Lustre=.false.), &
   Grp_GradFiles,Grp_EspfFiles, &
   FileEntry('ESPF.SAV','$Project.Espf.Save',BASE_WORKDIR,Multi=MULTI_NONE, &
             Readable=.true.,Writable=.true.,Save=.false.,Move=.false.,Purge=.false.,FastDir=.false.,Lustre=.false.), &
   Grp_SlapafFiles, &
   FileEntry('UDC.NG','$Project.Udc.NG',BASE_WORKDIR,Multi=MULTI_NONE, &
             Readable=.true.,Writable=.true.,Save=.false.,Move=.false.,Purge=.false.,FastDir=.false.,Lustre=.false.), &
   Grp_DkhFiles, &
   FileEntry('DEVNULL','purge.devnull',BASE_WORKDIR,Multi=MULTI_NONE, &
             Readable=.true.,Writable=.true.,Save=.false.,Move=.false.,Purge=.true.,FastDir=.false.,Lustre=.false.), &
   FileEntry('DEVSTDOUT','stdout',BASE_WORKDIR,Multi=MULTI_NONE, &
             Readable=.true.,Writable=.true.,Save=.false.,Move=.false.,Purge=.false.,FastDir=.false.,Lustre=.false.), &
   Grp_ChemPS2Files]

end module NumericalGradient_File_Map
