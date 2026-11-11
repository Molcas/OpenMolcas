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

use Prgm_File_Types, only: FileEntry, BASE_WORKDIR, MULTI_NONE, MULTI_APPEND
use Prgm_File_Groups, only: Grp_AOInts, Grp_ChemPS2Files, Grp_ChoInts, Grp_EspfFiles, Grp_GeoData, Grp_MoldenFiles, &
                            Grp_Orbitals, Grp_RasscfFiles, Grp_RysFiles, Grp_WfnFiles

implicit none
private
public :: RasscfFileEntries

type(FileEntry), parameter :: RasscfFileEntries(20+size(Grp_AOInts)+size(Grp_ChoInts)+size(Grp_RysFiles) &
                                                +size(Grp_RasscfFiles)+size(Grp_Orbitals)+size(Grp_WfnFiles) &
                                                +size(Grp_MoldenFiles)+size(Grp_ChemPS2Files)+size(Grp_EspfFiles) &
                                                +size(Grp_GeoData)) = &
  [FileEntry('RASSCINP','$Project.Rasscf.Input',BASE_WORKDIR,Multi=MULTI_NONE, &
             Readable=.true.,Writable=.true.,Save=.false.,Move=.false.,Purge=.false.,FastDir=.false.,Lustre=.false.), &
   Grp_AOInts,Grp_ChoInts, &
   FileEntry('MPPROP','$Project.MpProp',BASE_WORKDIR,Multi=MULTI_NONE, &
             Readable=.true.,Writable=.true.,Save=.false.,Move=.false.,Purge=.false.,FastDir=.false.,Lustre=.false.), &
   Grp_RysFiles, &
   FileEntry('JOBOLD','$Project$SubProject.JobOld',BASE_WORKDIR,Multi=MULTI_NONE, &
             Readable=.true.,Writable=.false.,Save=.false.,Move=.false.,Purge=.false.,FastDir=.false.,Lustre=.false.), &
   FileEntry('JOBIPH','$Project$SubProject.JobIph',BASE_WORKDIR,Multi=MULTI_NONE, &
             Readable=.true.,Writable=.true.,Save=.false.,Move=.false.,Purge=.false.,FastDir=.false.,Lustre=.false.), &
   FileEntry('VBWFN','$Project.VbWfn',BASE_WORKDIR,Multi=MULTI_NONE, &
             Readable=.true.,Writable=.true.,Save=.false.,Move=.false.,Purge=.false.,FastDir=.false.,Lustre=.false.), &
   Grp_RasscfFiles,Grp_Orbitals,Grp_WfnFiles, &
   FileEntry('LPDFTDM','$Project.tdm_4_lpdft.h5',BASE_WORKDIR,Multi=MULTI_NONE, &
             Readable=.true.,Writable=.true.,Save=.true.,Move=.false.,Purge=.false.,FastDir=.false.,Lustre=.false.), &
   FileEntry('NQGRID','$Project.NqGrid',BASE_WORKDIR,Multi=MULTI_NONE, &
             Readable=.true.,Writable=.true.,Save=.false.,Move=.false.,Purge=.false.,FastDir=.false.,Lustre=.false.), &
   Grp_MoldenFiles, &
   FileEntry('GV.off','$Project$SubProject.GV.off',BASE_WORKDIR,Multi=MULTI_NONE, &
             Readable=.true.,Writable=.true.,Save=.false.,Move=.false.,Purge=.false.,FastDir=.false.,Lustre=.false.), &
   FileEntry('GV1.off','$Project$SubProject.GV1.off',BASE_WORKDIR,Multi=MULTI_NONE, &
             Readable=.true.,Writable=.true.,Save=.false.,Move=.false.,Purge=.false.,FastDir=.false.,Lustre=.false.), &
   FileEntry('TRAONE','$Project.TraOne',BASE_WORKDIR,Multi=MULTI_APPEND, &
             Readable=.true.,Writable=.true.,Save=.true.,Move=.false.,Purge=.false.,FastDir=.false.,Lustre=.false.), &
   FileEntry('FCIDUMP','$Project.FciDmp',BASE_WORKDIR,Multi=MULTI_NONE, &
             Readable=.true.,Writable=.true.,Save=.true.,Move=.false.,Purge=.false.,FastDir=.false.,Lustre=.false.), &
   FileEntry('H5FCIDUMP','$Project.FciDmp.h5',BASE_WORKDIR,Multi=MULTI_NONE, &
             Readable=.true.,Writable=.true.,Save=.true.,Move=.false.,Purge=.false.,FastDir=.false.,Lustre=.false.), &
   FileEntry('FORT55','fort.55',BASE_WORKDIR,Multi=MULTI_NONE, &
             Readable=.true.,Writable=.true.,Save=.true.,Move=.false.,Purge=.false.,FastDir=.false.,Lustre=.false.), &
   FileEntry('FCINP','$Project.FciInp',BASE_WORKDIR,Multi=MULTI_NONE, &
             Readable=.true.,Writable=.true.,Save=.true.,Move=.false.,Purge=.false.,FastDir=.false.,Lustre=.false.), &
   Grp_ChemPS2Files,Grp_EspfFiles,Grp_GeoData, &
   FileEntry('ROT_HAM','H0_Rotate.txt',BASE_WORKDIR,Multi=MULTI_NONE, &
             Readable=.true.,Writable=.true.,Save=.false.,Move=.false.,Purge=.false.,FastDir=.false.,Lustre=.false.), &
   FileEntry('ROT_VEC','Do_Rotate.txt',BASE_WORKDIR,Multi=MULTI_NONE, &
             Readable=.true.,Writable=.false.,Save=.false.,Move=.false.,Purge=.false.,FastDir=.false.,Lustre=.false.), &
   FileEntry('ROT_HAM0','H0_Rotate0.txt',BASE_WORKDIR,Multi=MULTI_NONE, &
             Readable=.true.,Writable=.false.,Save=.false.,Move=.false.,Purge=.false.,FastDir=.false.,Lustre=.false.), &
   FileEntry('ROT_VEC0','Do_Rotate0.txt',BASE_WORKDIR,Multi=MULTI_NONE, &
             Readable=.true.,Writable=.false.,Save=.false.,Move=.false.,Purge=.false.,FastDir=.false.,Lustre=.false.), &
   FileEntry('VECDET','$Project$SubProject.VecDet',BASE_WORKDIR,Multi=MULTI_APPEND, &
             Readable=.true.,Writable=.true.,Save=.true.,Move=.false.,Purge=.false.,FastDir=.false.,Lustre=.false.), &
   FileEntry('LUPT2GRD','PT2GRD',BASE_WORKDIR,Multi=MULTI_APPEND, &
             Readable=.true.,Writable=.true.,Save=.false.,Move=.false.,Purge=.true.,FastDir=.false.,Lustre=.false.)]

end module Rasscf_File_Map
