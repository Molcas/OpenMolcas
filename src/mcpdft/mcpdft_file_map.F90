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

use Prgm_File_Types, only: FileEntry, BASE_WORKDIR, MULTI_NONE
use Prgm_File_Groups, only: Grp_AOInts, Grp_ChoInts, Grp_EspfFiles, Grp_GeoData, Grp_MoldenFiles, Grp_Orbitals, &
                            Grp_RasscfFiles, Grp_RysFiles, Grp_WfnFiles

implicit none
private
public :: McpdftFileEntries

type(FileEntry), parameter :: McpdftFileEntries(13+size(Grp_AOInts)+size(Grp_ChoInts)+size(Grp_RysFiles) &
                                                +size(Grp_RasscfFiles)+size(Grp_Orbitals)+size(Grp_WfnFiles) &
                                                +size(Grp_MoldenFiles)+size(Grp_EspfFiles)+size(Grp_GeoData)) = &
  [FileEntry('MCPDFINP','$Project.Mcpdft.Input',BASE_WORKDIR,Multi=MULTI_NONE, &
             Readable=.true.,Writable=.true.,Save=.false.,Move=.false.,Purge=.false.,FastDir=.false.,Lustre=.false.), &
   FileEntry('MOLEL','$Project.MolEl.dat',BASE_WORKDIR,Multi=MULTI_NONE, &
             Readable=.true.,Writable=.true.,Save=.false.,Move=.true.,Purge=.false.,FastDir=.false.,Lustre=.false.), &
   Grp_AOInts,Grp_ChoInts, &
   FileEntry('MPPROP','$Project.MpProp',BASE_WORKDIR,Multi=MULTI_NONE, &
             Readable=.true.,Writable=.true.,Save=.false.,Move=.false.,Purge=.false.,FastDir=.false.,Lustre=.false.), &
   Grp_RysFiles, &
   FileEntry('JOBOLD','$Project$SubProject.JobOld',BASE_WORKDIR,Multi=MULTI_NONE, &
             Readable=.true.,Writable=.false.,Save=.false.,Move=.false.,Purge=.false.,FastDir=.false.,Lustre=.false.), &
   FileEntry('JOBIPH','$Project$SubProject.JobIph',BASE_WORKDIR,Multi=MULTI_NONE, &
             Readable=.true.,Writable=.false.,Save=.false.,Move=.false.,Purge=.false.,FastDir=.false.,Lustre=.false.), &
   FileEntry('VBWFN','$Project.VbWfn',BASE_WORKDIR,Multi=MULTI_NONE, &
             Readable=.true.,Writable=.true.,Save=.false.,Move=.false.,Purge=.false.,FastDir=.false.,Lustre=.false.), &
   Grp_RasscfFiles,Grp_Orbitals,Grp_WfnFiles, &
   FileEntry('LPDFTDM','$Project.tdm_4_lpdft.h5',BASE_WORKDIR,Multi=MULTI_NONE, &
             Readable=.true.,Writable=.false.,Save=.false.,Move=.false.,Purge=.false.,FastDir=.false.,Lustre=.false.), &
   FileEntry('NQGRID','$Project.NqGrid',BASE_WORKDIR,Multi=MULTI_NONE, &
             Readable=.true.,Writable=.true.,Save=.false.,Move=.false.,Purge=.false.,FastDir=.false.,Lustre=.false.), &
   Grp_MoldenFiles, &
   FileEntry('GV.off','$Project$SubProject.GV.off',BASE_WORKDIR,Multi=MULTI_NONE, &
             Readable=.true.,Writable=.true.,Save=.false.,Move=.false.,Purge=.false.,FastDir=.false.,Lustre=.false.), &
   FileEntry('GV1.off','$Project$SubProject.GV1.off',BASE_WORKDIR,Multi=MULTI_NONE, &
             Readable=.true.,Writable=.true.,Save=.false.,Move=.false.,Purge=.false.,FastDir=.false.,Lustre=.false.), &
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
   Grp_EspfFiles,Grp_GeoData, &
   FileEntry('ROT_HAM','H0_Rotate.txt',BASE_WORKDIR,Multi=MULTI_NONE, &
             Readable=.true.,Writable=.false.,Save=.false.,Move=.false.,Purge=.false.,FastDir=.false.,Lustre=.false.), &
   FileEntry('ROT_VEC','Do_Rotate.txt',BASE_WORKDIR,Multi=MULTI_NONE, &
             Readable=.true.,Writable=.false.,Save=.false.,Move=.false.,Purge=.false.,FastDir=.false.,Lustre=.false.), &
   FileEntry('FIN_VEC','FinRotate.txt',BASE_WORKDIR,Multi=MULTI_NONE, &
             Readable=.true.,Writable=.false.,Save=.false.,Move=.false.,Purge=.false.,FastDir=.false.,Lustre=.false.)]

end module Mcpdft_File_Map
