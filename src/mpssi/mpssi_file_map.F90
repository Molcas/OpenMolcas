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

module Mpssi_File_Map

use Prgm_File_Types, only: FileEntry, BASE_WORKDIR
use Prgm_File_Groups, only: Grp_StateInteraction

implicit none
private
public :: MpssiFileEntries

! Only the attributes that differ from the defaults are given. The defaults
! (see Prgm_File_Types) are: Multi=MULTI_NONE, Readable=.true., Writable=.true.,
! Copy=.false., Move=.false., Purge=.false., FastDir=.false., Lustre=.false.
type(FileEntry), parameter :: MpssiFileEntries(2+size(Grp_StateInteraction)) = &
                              [FileEntry('MPSSIINP','$Project.Mpssi.Input',BASE_WORKDIR), &
                               Grp_StateInteraction, &
                               FileEntry('RASSIWFN','$Project$SubProject.mpssi.h5',BASE_WORKDIR,Copy=.true.)]

end module Mpssi_File_Map
