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

module Level_File_Map

use Prgm_File_Types, only: FileEntry, BASE_WORKDIR

implicit none
private
public :: LevelFileEntries

! Only the attributes that differ from the defaults are given. The defaults
! (see Prgm_File_Types) are: Multi=MULTI_NONE, Readable=.true., Writable=.true.,
! Copy=.false., Move=.false., Purge=.false., FastDir=.false., Lustre=.false.
type(FileEntry), parameter :: LevelFileEntries(9) = &
                              [FileEntry('LEVELINP','$Project.Level.Input',BASE_WORKDIR), &
                               FileEntry('LEVEL6','$Project.Level.6',BASE_WORKDIR,Copy=.true.), &
                               FileEntry('LEVEL7','$Project.Level.7',BASE_WORKDIR,Copy=.true.), &
                               FileEntry('LEVEL8','$Project.Level.8',BASE_WORKDIR,Copy=.true.), &
                               FileEntry('LEVEL9','$Project.Level.9',BASE_WORKDIR,Copy=.true.), &
                               FileEntry('LEVEL10','$Project.Level.10',BASE_WORKDIR,Copy=.true.), &
                               FileEntry('LEVEL11','$Project.Level.11',BASE_WORKDIR,Copy=.true.), &
                               FileEntry('LEVEL25','$Project.Level.25',BASE_WORKDIR,Copy=.true.), &
                               FileEntry('LEVEL26','$Project.Level.26',BASE_WORKDIR,Copy=.true.)]

end module Level_File_Map
