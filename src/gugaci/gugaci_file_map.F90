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

module Gugaci_File_Map

use Prgm_File_Types, only: FileEntry, BASE_WORKDIR, MULTI_APPEND

implicit none
private
public :: GugaciFileEntries

! Only the attributes that differ from the defaults are given. The defaults
! (see Prgm_File_Types) are: Multi=MULTI_NONE, Readable=.true., Writable=.true.,
! Copy=.false., Move=.false., Purge=.false., FastDir=.false., Lustre=.false.
type(FileEntry), parameter :: GugaciFileEntries(13) = &
                              [FileEntry('GUGACINP','$Project.Gugaci.Input',BASE_WORKDIR,Writable=.false.), &
                               FileEntry('CIDRT','$Project.CiDrt',BASE_WORKDIR,Writable=.false.), &
                               FileEntry('TRAONE','$Project.TraOne',BASE_WORKDIR,Writable=.false.), &
                               FileEntry('TRAINT','$Project.TraInt',BASE_WORKDIR,Writable=.false.), &
                               FileEntry('ONEINT','$Project.OneInt',BASE_WORKDIR,Multi=MULTI_APPEND,Writable=.false.), &
                               FileEntry('CIINT','$Project.FT14F01',BASE_WORKDIR,Purge=.true.), &
                               FileEntry('CILOOP','$Project.FT15F01',BASE_WORKDIR,Purge=.true.), &
                               FileEntry('CIDIA','$Project.FT16F01',BASE_WORKDIR,Purge=.true.), &
                               FileEntry('CIVEC','$Project.CiVec',BASE_WORKDIR), &
                               FileEntry('CIDEN','$Project.FT21F01',BASE_WORKDIR), &
                               FileEntry('CITV1','$Project.FT25F01',BASE_WORKDIR,Multi=MULTI_APPEND,Purge=.true.), &
                               FileEntry('CITV2','$Project.FT26F01',BASE_WORKDIR,Multi=MULTI_APPEND,Purge=.true.), &
                               FileEntry('CIMO','$Project.CiMO',BASE_WORKDIR)]

end module Gugaci_File_Map
