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

module Seward_File_Map

use Prgm_File_Types, only: FileEntry, BASE_WORKDIR, MULTI_NONE
use Prgm_File_Groups, only: Grp_AOInts, Grp_ChoFiles, Grp_ChoInts, Grp_ChoTmpFiles, Grp_DkhFiles, &
                            Grp_MoldenFiles, Grp_Orbitals, Grp_RysFiles, Grp_SewInts, Grp_WfnFiles
# ifdef _HAVE_EXTRA_
use Prgm_File_Groups, only: Grp_FindSym
# endif

implicit none
private
public :: SewardFileEntries

type(FileEntry), parameter :: SewardFileEntries(6+size(Grp_AOInts)+size(Grp_ChoInts)+size(Grp_SewInts) &
                                                +size(Grp_RysFiles)+size(Grp_MoldenFiles)+size(Grp_WfnFiles) &
                                                +size(Grp_Orbitals)+size(Grp_ChoFiles)+size(Grp_ChoTmpFiles) &
                                                +size(Grp_DkhFiles) &
# ifdef _HAVE_EXTRA_
                                                +size(Grp_FindSym) &
# endif
                                                ) = &
  [FileEntry('SEWARINP','$Project.Seward.Input',BASE_WORKDIR,Multi=MULTI_NONE, &
             Readable=.true.,Writable=.true.,Save=.false.,Move=.false.,Purge=.false.,FastDir=.false.,Lustre=.false.), &
   Grp_AOInts,Grp_ChoInts,Grp_SewInts,Grp_RysFiles,Grp_MoldenFiles,Grp_WfnFiles, &
   Grp_Orbitals,Grp_ChoFiles,Grp_ChoTmpFiles,Grp_DkhFiles, &
   FileEntry('NQGRID','$Project.NqGrid',BASE_WORKDIR,Multi=MULTI_NONE, &
             Readable=.true.,Writable=.true.,Save=.false.,Move=.false.,Purge=.false.,FastDir=.false.,Lustre=.false.), &
# ifdef _HAVE_EXTRA_
   Grp_FindSym, &
# endif
   FileEntry('UDC.Saddle','$Project.Udc.saddle',BASE_WORKDIR,Multi=MULTI_NONE, &
             Readable=.true.,Writable=.true.,Save=.false.,Move=.false.,Purge=.false.,FastDir=.false.,Lustre=.false.), &
   FileEntry('RUNREAC','$Project.Reac.RunFile',BASE_WORKDIR,Multi=MULTI_NONE, &
             Readable=.true.,Writable=.true.,Save=.false.,Move=.false.,Purge=.false.,FastDir=.false.,Lustre=.false.), &
   FileEntry('RUNPROD','$Project.Prod.RunFile',BASE_WORKDIR,Multi=MULTI_NONE, &
             Readable=.true.,Writable=.true.,Save=.false.,Move=.false.,Purge=.false.,FastDir=.false.,Lustre=.false.), &
   FileEntry('TMPPRP','purge.TmpPrp',BASE_WORKDIR,Multi=MULTI_NONE, &
             Readable=.true.,Writable=.true.,Save=.false.,Move=.false.,Purge=.true.,FastDir=.false.,Lustre=.false.)]

end module Seward_File_Map
