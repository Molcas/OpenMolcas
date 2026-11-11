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

module Casvb_File_Map

use Prgm_File_Types, only: FileEntry, BASE_WORKDIR, MULTI_NONE
use Prgm_File_Groups, only: Grp_AOInts, Grp_ChoInts, Grp_MoldenFiles, Grp_RasscfFiles, Grp_RysFiles

implicit none
private
public :: CasvbFileEntries

type(FileEntry), parameter :: CasvbFileEntries(4+size(Grp_AOInts)+size(Grp_ChoInts)+size(Grp_RysFiles) &
                                               +size(Grp_MoldenFiles)+size(Grp_RasscfFiles)) = &
  [FileEntry('CASVBINP','$Project.Casvb.Input',BASE_WORKDIR,Multi=MULTI_NONE, &
             Readable=.true.,Writable=.true.,Save=.false.,Move=.false.,Purge=.false.,FastDir=.false.,Lustre=.false.), &
   Grp_AOInts,Grp_ChoInts,Grp_RysFiles,Grp_MoldenFiles,Grp_RasscfFiles, &
   FileEntry('JOBOLD','$Project$SubProject.JobOld',BASE_WORKDIR,Multi=MULTI_NONE, &
             Readable=.true.,Writable=.false.,Save=.false.,Move=.false.,Purge=.false.,FastDir=.false.,Lustre=.false.), &
   FileEntry('JOBIPH','$Project$SubProject.JobIph',BASE_WORKDIR,Multi=MULTI_NONE, &
             Readable=.true.,Writable=.true.,Save=.false.,Move=.false.,Purge=.false.,FastDir=.false.,Lustre=.false.), &
   FileEntry('VBWFN','$Project$SubProject.VbWfn',BASE_WORKDIR,Multi=MULTI_NONE, &
             Readable=.true.,Writable=.true.,Save=.false.,Move=.false.,Purge=.false.,FastDir=.false.,Lustre=.false.)]

end module Casvb_File_Map
