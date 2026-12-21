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

module Mckinley_File_Map

use Prgm_File_Types, only: BASE_WORKDIR, FileEntry, MULTI_APPEND
use Prgm_File_Groups, only: Grp_RysFiles

implicit none
private
public :: MckinleyFileEntries

! Only the attributes that differ from the defaults are given. The defaults
! (see Prgm_File_Types) are: Multi=MULTI_NONE, Readable=.true., Writable=.true.,
! Copy=.false., Move=.false., Purge=.false., FastDir=.false., Lustre=.false.
type(FileEntry), parameter :: MckinleyFileEntries(11+size(Grp_RysFiles)) = &
                              [FileEntry('MCKININP','$Project.Mckinley.Input',BASE_WORKDIR), &
                               FileEntry('ONEINT','$Project.OneInt',BASE_WORKDIR,Multi=MULTI_APPEND), &
                               Grp_RysFiles, &
                               FileEntry('MCKINT','$Project.MckInt',BASE_WORKDIR), &
                               FileEntry('SEWARINP','$Project.Seward.Input',BASE_WORKDIR), &
                               FileEntry('SCFINP','$Project.Scf.Input',BASE_WORKDIR), &
                               FileEntry('ESPFINP','$Project.Espf.Input',BASE_WORKDIR), &
                               FileEntry('RASSCINP','$Project.Rasscf.Input',BASE_WORKDIR), &
                               FileEntry('MCPDFINP','$Project.Mcpdft.Input',BASE_WORKDIR), &
                               FileEntry('CASPTINP','$Project.Caspt2.Input',BASE_WORKDIR), &
                               FileEntry('CCSDTINP','$Project.Ccsdt.Input',BASE_WORKDIR), &
                               FileEntry('MBPT2INP','$Project.Mbpt2.Input',BASE_WORKDIR)]

end module Mckinley_File_Map
