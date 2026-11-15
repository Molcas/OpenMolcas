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

module Vibrot_File_Map

use Prgm_File_Types, only: FileEntry, BASE_WORKDIR, MULTI_APPEND

implicit none
private
public :: VibrotFileEntries

! Only the attributes that differ from the defaults are given. The defaults
! (see Prgm_File_Types) are: Multi=MULTI_NONE, Readable=.true., Writable=.true.,
! Copy=.false., Move=.false., Purge=.false., FastDir=.false., Lustre=.false.
type(FileEntry), parameter :: VibrotFileEntries(5) = &
                              [FileEntry('VIBROINP','$Project.Vibrot.Input',BASE_WORKDIR), &
                               FileEntry('VIBWVS','$Project.VibWvs',BASE_WORKDIR,Copy=.true.), &
                               FileEntry('VIBWVS1','$Project.VibWvs1',BASE_WORKDIR), &
                               FileEntry('VIBWVS2','$Project.VibWvs2',BASE_WORKDIR), &
                               FileEntry('VIBPLT','$Project.VibPlt',BASE_WORKDIR,Multi=MULTI_APPEND,Copy=.true.)]

end module Vibrot_File_Map
