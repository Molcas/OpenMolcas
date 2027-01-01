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

module Slapaf_File_Map

use Prgm_File_Types, only: BASE_WORKDIR, FileEntry, MULTI_INSERT
use Prgm_File_Groups, only: Grp_EspfFiles, Grp_FreqFiles, Grp_GradFiles, Grp_MoldenFiles, Grp_SlapafFiles

implicit none
private
public :: SlapafFileEntries

! Only the attributes that differ from the defaults are given. The defaults
! (see Prgm_File_Types) are: Multi=MULTI_NONE, Readable=.true., Writable=.true.,
! Copy=.false., Move=.false., Purge=.false., FastDir=.false., Lustre=.false.
type(FileEntry), parameter :: SlapafFileEntries(9+size(Grp_GradFiles)+size(Grp_EspfFiles)+size(Grp_SlapafFiles) &
                                                +size(Grp_MoldenFiles)+size(Grp_FreqFiles)) = &
                              [FileEntry('SLAPAINP','$Project.Slapaf.Input',BASE_WORKDIR), &
                               Grp_GradFiles,Grp_EspfFiles,Grp_SlapafFiles,Grp_MoldenFiles,Grp_FreqFiles, &
                               FileEntry('STRUCTURE','$Project$SubProject.structure',BASE_WORKDIR,Copy=.true.), &
                               FileEntry('UNSYM','$Project.UnSym',BASE_WORKDIR), &
                               FileEntry('RUNREAC','$Project.Reac.RunFile',BASE_WORKDIR), &
                               FileEntry('RUNPROD','$Project.Prod.RunFile',BASE_WORKDIR), &
                               FileEntry('RASORB','$Project$SubProject.RasOrb',BASE_WORKDIR), &
                               FileEntry('RASWFN','$Project$SubProject.rasscf.h5',BASE_WORKDIR), &
                               FileEntry('JOBIPH','$Project$SubProject.JobIph',BASE_WORKDIR), &
                               FileEntry('SLAPAFCHK','$Project$SubProject.slapaf.h5',BASE_WORKDIR,Multi=MULTI_INSERT,Copy=.true.)]

end module Slapaf_File_Map
