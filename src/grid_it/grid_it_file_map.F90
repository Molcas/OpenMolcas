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

module Grid_It_File_Map

use Prgm_File_Types, only: BASE_WORKDIR, FileEntry, MULTI_APPEND
use Prgm_File_Groups, only: Grp_Orbitals

implicit none
private
public :: GridItFileEntries

! Only the attributes that differ from the defaults are given. The defaults
! (see Prgm_File_Types) are: Multi=MULTI_NONE, Readable=.true., Writable=.true.,
! Copy=.false., Move=.false., Purge=.false., FastDir=.false., Lustre=.false.
type(FileEntry), parameter :: GridItFileEntries(9+size(Grp_Orbitals)) = &
                              [FileEntry('GRID_INP','$Project.Grid_it.Input',BASE_WORKDIR,Writable=.false.), &
                               FileEntry('ONEINT','$Project.OneInt',BASE_WORKDIR,Multi=MULTI_APPEND,Writable=.false.), &
                               FileEntry('M2MSI','$Project.grid',BASE_WORKDIR,Copy=.true.), &
                               FileEntry('AM2MSI','$Project.a.grid',BASE_WORKDIR,Copy=.true.), &
                               FileEntry('BM2MSI','$Project.b.grid',BASE_WORKDIR,Copy=.true.), &
                               FileEntry('LUSCUS','$Project.lus',BASE_WORKDIR,Copy=.true.), &
                               FileEntry('AM2L','$Project.a.lus',BASE_WORKDIR,Copy=.true.), &
                               FileEntry('BM2L','$Project.b.lus',BASE_WORKDIR,Copy=.true.), &
                               FileEntry('CHARGEFILE','$Project.Charge',BASE_WORKDIR), &
                               Grp_Orbitals]

end module Grid_It_File_Map
