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

module Genano_File_Map

use Prgm_File_Types, only: BASE_WORKDIR, FileEntry

implicit none
private
public :: GenanoFileEntries

! Only the attributes that differ from the defaults are given. The defaults
! (see Prgm_File_Types) are: Multi=MULTI_NONE, Readable=.true., Writable=.true.,
! Copy=.false., Move=.false., Purge=.false., FastDir=.false., Lustre=.false.
type(FileEntry), parameter :: GenanoFileEntries(4) = &
                              [FileEntry('GENANINP','$Project.Genano.Input',BASE_WORKDIR), &
                               FileEntry('PROJ','$Project.Proj',BASE_WORKDIR), &
                               FileEntry('ANO','$Project.Ano',BASE_WORKDIR,Copy=.true.), &
                               FileEntry('FIG','$Project.Fig',BASE_WORKDIR,Copy=.true.)]

end module Genano_File_Map
