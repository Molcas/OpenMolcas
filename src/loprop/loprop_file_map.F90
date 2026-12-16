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

use Prgm_File_Types, only: BASE_WORKDIR, FileEntry, MULTI_APPEND
use Prgm_File_Groups, only: Grp_AOInts, Grp_ChoInts, Grp_ChoTmpFiles, Grp_MoldenFiles, Grp_Orbitals, Grp_RasscfFiles, &
                            Grp_RysFiles, Grp_ScfFiles

implicit none
private
public :: LopropFileEntries

! Only the attributes that differ from the defaults are given. The defaults
! (see Prgm_File_Types) are: Multi=MULTI_NONE, Readable=.true., Writable=.true.,
! Copy=.false., Move=.false., Purge=.false., FastDir=.false., Lustre=.false.
type(FileEntry), parameter :: LopropFileEntries(31+size(Grp_AOInts)+size(Grp_ChoInts)+size(Grp_ChoTmpFiles) &
                                                +size(Grp_Orbitals)+size(Grp_RysFiles)+size(Grp_ScfFiles) &
                                                +size(Grp_MoldenFiles)+size(Grp_RasscfFiles)) = &
                              [FileEntry('LOPROINP','$Project.Loprop.Input',BASE_WORKDIR), &
                               Grp_AOInts,Grp_ChoInts,Grp_ChoTmpFiles,Grp_Orbitals, &
                               FileEntry('SCFINP','$Project.Scf.Input',BASE_WORKDIR,Writable=.false.), &
                               FileEntry('RASSCINP','$Project.Rasscf.Input',BASE_WORKDIR,Writable=.false.), &
                               FileEntry('RASSCF.INPUT','$Project.Rasscf.Input',BASE_WORKDIR,Writable=.false.), &
                               FileEntry('CASPTINP','$Project.Caspt2.Input',BASE_WORKDIR,Writable=.false.), &
                               FileEntry('MPPROP','$Project.MpProp',BASE_WORKDIR), &
                               FileEntry('ONEINTP','$Project.OneIntP',BASE_WORKDIR,Multi=MULTI_APPEND,Writable=.false.), &
                               FileEntry('USERDEN','$Project.UserDen',BASE_WORKDIR,Writable=.false.), &
                               FileEntry('USERDEN1','$Project.UserDen1',BASE_WORKDIR,Writable=.false.), &
                               FileEntry('USERDEN2','$Project.UserDen2',BASE_WORKDIR,Writable=.false.), &
                               FileEntry('USERDEN3','$Project.UserDen3',BASE_WORKDIR,Writable=.false.), &
                               FileEntry('USERDEN4','$Project.UserDen4',BASE_WORKDIR,Writable=.false.), &
                               FileEntry('USERDEN5','$Project.UserDen5',BASE_WORKDIR,Writable=.false.), &
                               FileEntry('USERDEN6','$Project.UserDen6',BASE_WORKDIR,Writable=.false.), &
                               FileEntry('PRDEN','$Project.PrDen',BASE_WORKDIR), &
                               FileEntry('SUBDEN','$Project.SubDen',BASE_WORKDIR,Writable=.false.), &
                               FileEntry('TOFILE','$Project.ToFile',BASE_WORKDIR,Writable=.false.), &
                               Grp_RysFiles,Grp_ScfFiles, &
                               FileEntry('NQGRID','$Project.NqGrid',BASE_WORKDIR), &
                               Grp_MoldenFiles, &
                               FileEntry('GV.off','$Project.GV.off',BASE_WORKDIR), &
                               FileEntry('GV1.off','$Project.GV1.off',BASE_WORKDIR), &
                               FileEntry('JOBOLD','$Project$Project.JobOld',BASE_WORKDIR,Writable=.false.), &
                               FileEntry('JOBIPH','$Project$Project.JobIph',BASE_WORKDIR), &
                               FileEntry('VBWFN','$Project.VbWfn',BASE_WORKDIR), &
                               Grp_RasscfFiles, &
                               FileEntry('JOBMIX','$Project$Project.JobMix',BASE_WORKDIR,Writable=.false.), &
                               FileEntry('LUCIEX','purge.tmp007',BASE_WORKDIR,Purge=.true.), &
                               FileEntry('MOLONE','purge.tmp009',BASE_WORKDIR,Purge=.true.), &
                               FileEntry('LUHLF1','purge.tmp001',BASE_WORKDIR,Multi=MULTI_APPEND,Purge=.true.), &
                               FileEntry('LUHLF2','purge.tmp002',BASE_WORKDIR,Multi=MULTI_APPEND,Purge=.true.), &
                               FileEntry('LUHLF3','purge.tmp003',BASE_WORKDIR,Multi=MULTI_APPEND,Purge=.true.), &
                               FileEntry('MOLINT','purge.tmp004',BASE_WORKDIR,Multi=MULTI_APPEND,Purge=.true.), &
                               FileEntry('DIFFPR','$Project.DiffPr',BASE_WORKDIR)]

end module Loprop_File_Map
