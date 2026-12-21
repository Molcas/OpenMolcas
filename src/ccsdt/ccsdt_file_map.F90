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

module Ccsdt_File_Map

use Prgm_File_Types, only: BASE_WORKDIR, FileEntry, MULTI_APPEND
use Prgm_File_Groups, only: Grp_GeoData

implicit none
private
public :: CcsdtFileEntries

! Only the attributes that differ from the defaults are given. The defaults
! (see Prgm_File_Types) are: Multi=MULTI_NONE, Readable=.true., Writable=.true.,
! Copy=.false., Move=.false., Purge=.false., FastDir=.false., Lustre=.false.
type(FileEntry), parameter :: CcsdtFileEntries(12+size(Grp_GeoData)) = &
                              [FileEntry('CCSDTINP','$Project.Ccsdt.Input',BASE_WORKDIR), &
                               FileEntry('JOBIPH','$Project$SubProject.JobIph',BASE_WORKDIR,Writable=.false.), &
                               FileEntry('TEMPDA','TEMPDA',BASE_WORKDIR,Multi=MULTI_APPEND,Purge=.true.), &
                               FileEntry('Temp','Temp',BASE_WORKDIR,Multi=MULTI_APPEND,Purge=.true.), &
                               FileEntry('T3VVVO','$Project.T3VVVO',BASE_WORKDIR), &
                               FileEntry('TRAONE','$Project.TraOne',BASE_WORKDIR), &
                               FileEntry('TRAINT','$Project.TraInt',BASE_WORKDIR,Multi=MULTI_APPEND), &
                               FileEntry('INPDAT','$Project.InpDat',BASE_WORKDIR), &
                               FileEntry('INTA','$Project.IntA',BASE_WORKDIR,Multi=MULTI_APPEND), &
                               FileEntry('INTSTA','$Project.IntSTA',BASE_WORKDIR), &
                               FileEntry('TEMP000','$Project.CCtemp',BASE_WORKDIR,Purge=.true.), &
                               FileEntry('RSTART','$Project.CCampl',BASE_WORKDIR), &
                               Grp_GeoData]

end module Ccsdt_File_Map
