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

module Gugadrt_File_Map

use Prgm_File_Types, only: FileEntry, BASE_WORKDIR

implicit none
private
public :: GugadrtFileEntries

! Only the attributes that differ from the defaults are given. The defaults
! (see Prgm_File_Types) are: Multi=MULTI_NONE, Readable=.true., Writable=.true.,
! Copy=.false., Move=.false., Purge=.false., FastDir=.false., Lustre=.false.
type(FileEntry), parameter :: GugadrtFileEntries(4) = &
                              [FileEntry('GUGADINP','$Project.Gugadrt.Input',BASE_WORKDIR,Writable=.false.), &
                               FileEntry('CIDRT','$Project.CiDrt',BASE_WORKDIR), &
                               FileEntry('TRAONE','$Project.TraOne',BASE_WORKDIR), &
                               FileEntry('CIMO','$Project.CiMO',BASE_WORKDIR)]

end module Gugadrt_File_Map
