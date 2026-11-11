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

use Prgm_File_Types, only: FileEntry, BASE_WORKDIR, MULTI_NONE, MULTI_APPEND
use Prgm_File_Groups, only: Grp_AOInts, Grp_ChoInts, Grp_EspfFiles, Grp_GeoData, Grp_MoldenFiles, Grp_Orbitals, &
                            Grp_RysFiles, Grp_WfnFiles

implicit none
private
public :: Caspt2FileEntries

type(FileEntry), parameter :: Caspt2FileEntries(29+size(Grp_AOInts)+size(Grp_ChoInts)+size(Grp_Orbitals) &
                                                +size(Grp_WfnFiles)+size(Grp_MoldenFiles)+size(Grp_EspfFiles) &
                                                +size(Grp_RysFiles)+size(Grp_GeoData)) = &
  [FileEntry('CASPTINP','$Project.Caspt2.Input',BASE_WORKDIR,Multi=MULTI_NONE, &
             Readable=.true.,Writable=.false.,Save=.false.,Move=.false.,Purge=.false.,FastDir=.false.,Lustre=.false.), &
   Grp_AOInts,Grp_ChoInts,Grp_Orbitals,Grp_WfnFiles, &
   FileEntry('MPPROP','$Project.MpProp',BASE_WORKDIR,Multi=MULTI_NONE, &
             Readable=.true.,Writable=.true.,Save=.false.,Move=.false.,Purge=.false.,FastDir=.false.,Lustre=.false.), &
   FileEntry('JOBIPH','$Project$SubProject.JobIph',BASE_WORKDIR,Multi=MULTI_NONE, &
             Readable=.true.,Writable=.false.,Save=.false.,Move=.false.,Purge=.false.,FastDir=.false.,Lustre=.false.), &
   FileEntry('JOBMIX','$Project$SubProject.JobMix',BASE_WORKDIR,Multi=MULTI_NONE, &
             Readable=.true.,Writable=.false.,Save=.false.,Move=.false.,Purge=.false.,FastDir=.false.,Lustre=.false.), &
   FileEntry('LUHLF1','purge.hlf1',BASE_WORKDIR,Multi=MULTI_APPEND, &
             Readable=.true.,Writable=.true.,Save=.false.,Move=.false.,Purge=.true.,FastDir=.false.,Lustre=.false.), &
   FileEntry('LUHLF2','purge.hlf2',BASE_WORKDIR,Multi=MULTI_APPEND, &
             Readable=.true.,Writable=.true.,Save=.false.,Move=.false.,Purge=.true.,FastDir=.false.,Lustre=.false.), &
   FileEntry('LUHLF3','purge.hlf3',BASE_WORKDIR,Multi=MULTI_APPEND, &
             Readable=.true.,Writable=.true.,Save=.false.,Move=.false.,Purge=.true.,FastDir=.false.,Lustre=.false.), &
   FileEntry('MOLINT','purge.molint',BASE_WORKDIR,Multi=MULTI_APPEND, &
             Readable=.true.,Writable=.true.,Save=.false.,Move=.false.,Purge=.true.,FastDir=.false.,Lustre=.false.), &
   FileEntry('DRARR','purge.drarr',BASE_WORKDIR,Multi=MULTI_APPEND, &
             Readable=.true.,Writable=.true.,Save=.false.,Move=.false.,Purge=.true.,FastDir=.false.,Lustre=.false.), &
   FileEntry('DRARRT','purge.drarrt',BASE_WORKDIR,Multi=MULTI_APPEND, &
             Readable=.true.,Writable=.true.,Save=.false.,Move=.false.,Purge=.true.,FastDir=.false.,Lustre=.false.), &
   FileEntry('LUDMAT','purge.dmat',BASE_WORKDIR,Multi=MULTI_APPEND, &
             Readable=.true.,Writable=.true.,Save=.false.,Move=.false.,Purge=.true.,FastDir=.false.,Lustre=.false.), &
   FileEntry('LUCIEX','purge.ciex',BASE_WORKDIR,Multi=MULTI_NONE, &
             Readable=.true.,Writable=.true.,Save=.false.,Move=.false.,Purge=.true.,FastDir=.false.,Lustre=.false.), &
   FileEntry('LUSOLV','purge.solv',BASE_WORKDIR,Multi=MULTI_APPEND, &
             Readable=.true.,Writable=.true.,Save=.false.,Move=.false.,Purge=.true.,FastDir=.false.,Lustre=.false.), &
   FileEntry('MOLONE','purge.molone',BASE_WORKDIR,Multi=MULTI_NONE, &
             Readable=.true.,Writable=.true.,Save=.false.,Move=.false.,Purge=.true.,FastDir=.false.,Lustre=.false.), &
   FileEntry('LUSBT','purge.sbt',BASE_WORKDIR,Multi=MULTI_APPEND, &
             Readable=.true.,Writable=.true.,Save=.false.,Move=.false.,Purge=.true.,FastDir=.false.,Lustre=.false.), &
   FileEntry('RHS_01','purge.rhs01',BASE_WORKDIR,Multi=MULTI_APPEND, &
             Readable=.true.,Writable=.true.,Save=.false.,Move=.false.,Purge=.true.,FastDir=.false.,Lustre=.false.), &
   FileEntry('RHS_02','purge.rhs02',BASE_WORKDIR,Multi=MULTI_APPEND, &
             Readable=.true.,Writable=.true.,Save=.false.,Move=.false.,Purge=.true.,FastDir=.false.,Lustre=.false.), &
   FileEntry('RHS_03','purge.rhs03',BASE_WORKDIR,Multi=MULTI_APPEND, &
             Readable=.true.,Writable=.true.,Save=.false.,Move=.false.,Purge=.true.,FastDir=.false.,Lustre=.false.), &
   FileEntry('RHS_04','purge.rhs04',BASE_WORKDIR,Multi=MULTI_APPEND, &
             Readable=.true.,Writable=.true.,Save=.false.,Move=.false.,Purge=.true.,FastDir=.false.,Lustre=.false.), &
   FileEntry('RHS_05','purge.rhs05',BASE_WORKDIR,Multi=MULTI_APPEND, &
             Readable=.true.,Writable=.true.,Save=.false.,Move=.false.,Purge=.true.,FastDir=.false.,Lustre=.false.), &
   FileEntry('RHS_06','purge.rhs06',BASE_WORKDIR,Multi=MULTI_APPEND, &
             Readable=.true.,Writable=.true.,Save=.false.,Move=.false.,Purge=.true.,FastDir=.false.,Lustre=.false.), &
   FileEntry('RHS_07','purge.rhs07',BASE_WORKDIR,Multi=MULTI_APPEND, &
             Readable=.true.,Writable=.true.,Save=.false.,Move=.false.,Purge=.true.,FastDir=.false.,Lustre=.false.), &
   FileEntry('RHS_08','purge.rhs08',BASE_WORKDIR,Multi=MULTI_APPEND, &
             Readable=.true.,Writable=.true.,Save=.false.,Move=.false.,Purge=.true.,FastDir=.false.,Lustre=.false.), &
   FileEntry('LUPT2','PT2_Lag',BASE_WORKDIR,Multi=MULTI_NONE, &
             Readable=.true.,Writable=.true.,Save=.false.,Move=.false.,Purge=.false.,FastDir=.false.,Lustre=.false.), &
   FileEntry('LUAPT2','A_PT2',BASE_WORKDIR,Multi=MULTI_NONE, &
             Readable=.true.,Writable=.true.,Save=.false.,Move=.false.,Purge=.false.,FastDir=.false.,Lustre=.false.), &
   FileEntry('LUGAMMA','GAMMA',BASE_WORKDIR,Multi=MULTI_NONE, &
             Readable=.true.,Writable=.true.,Save=.false.,Move=.false.,Purge=.false.,FastDir=.false.,Lustre=.false.), &
   FileEntry('LUCMOPT2','CMOPT2',BASE_WORKDIR,Multi=MULTI_NONE, &
             Readable=.true.,Writable=.true.,Save=.false.,Move=.false.,Purge=.false.,FastDir=.false.,Lustre=.false.), &
   FileEntry('LUSTD','purge.std',BASE_WORKDIR,Multi=MULTI_APPEND, &
             Readable=.true.,Writable=.true.,Save=.false.,Move=.false.,Purge=.true.,FastDir=.false.,Lustre=.false.), &
   FileEntry('LUPT2GRD','PT2GRD',BASE_WORKDIR,Multi=MULTI_APPEND, &
             Readable=.true.,Writable=.true.,Save=.false.,Move=.false.,Purge=.false.,FastDir=.false.,Lustre=.false.), &
   Grp_MoldenFiles,Grp_EspfFiles,Grp_RysFiles,Grp_GeoData]

end module Caspt2_File_Map
