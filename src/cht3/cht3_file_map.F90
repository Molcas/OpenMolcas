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

module Cht3_File_Map

use Prgm_File_Types, only: BASE_WORKDIR, FileEntry, MULTI_APPEND
use Prgm_File_Groups, only: Grp_ChoInts, Grp_GeoData

implicit none
private
public :: Cht3FileEntries

! Only the attributes that differ from the defaults are given. The defaults
! (see Prgm_File_Types) are: Multi=MULTI_NONE, Readable=.true., Writable=.true.,
! Copy=.false., Move=.false., Purge=.false., FastDir=.false., Lustre=.false.
type(FileEntry), parameter :: Cht3FileEntries(20+size(Grp_ChoInts)+size(Grp_GeoData)) = &
                              [FileEntry('CHT3INP','$Project.Cht3.Input',BASE_WORKDIR), &
                               Grp_ChoInts, &
                               FileEntry('L0vctr','$Project.L0vctr',BASE_WORKDIR,Multi=MULTI_APPEND), &
                               FileEntry('L1vc','$Project.L1vc',BASE_WORKDIR,Multi=MULTI_APPEND), &
                               FileEntry('L20','$Project.L20',BASE_WORKDIR,Multi=MULTI_APPEND), &
                               FileEntry('CD1TMP','$Project.CD1TMP',BASE_WORKDIR,Multi=MULTI_APPEND), &
                               FileEntry('I0intg','$Project.I0intg',BASE_WORKDIR,Multi=MULTI_APPEND), &
                               FileEntry('I1in','$Project.I1in',BASE_WORKDIR,Multi=MULTI_APPEND), &
                               FileEntry('I20','$Project.I20',BASE_WORKDIR,Multi=MULTI_APPEND), &
                               FileEntry('I30','$Project.I30',BASE_WORKDIR,Multi=MULTI_APPEND), &
                               FileEntry('T20','$Project.T20',BASE_WORKDIR,Multi=MULTI_APPEND), &
                               FileEntry('W30','$Project.W30',BASE_WORKDIR,Multi=MULTI_APPEND), &
                               FileEntry('W40','$Project.W40',BASE_WORKDIR,Multi=MULTI_APPEND), &
                               FileEntry('X10','$Project.X10',BASE_WORKDIR,Multi=MULTI_APPEND), &
                               FileEntry('X20','$Project.X20',BASE_WORKDIR,Multi=MULTI_APPEND), &
                               FileEntry('X30','$Project.X30',BASE_WORKDIR,Multi=MULTI_APPEND), &
                               FileEntry('RstFil','$Project.RstFil',BASE_WORKDIR), &
                               FileEntry('KMATAA','$Project.KMATAA',BASE_WORKDIR,Multi=MULTI_APPEND), &
                               FileEntry('KMATBA','$Project.KMATBA',BASE_WORKDIR,Multi=MULTI_APPEND), &
                               FileEntry('LMATAA','$Project.LMATAA',BASE_WORKDIR,Multi=MULTI_APPEND), &
                               FileEntry('LMATBA','$Project.LMATBA',BASE_WORKDIR,Multi=MULTI_APPEND), &
                               Grp_GeoData]

end module Cht3_File_Map
