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

use Prgm_File_Types, only: FileEntry, BASE_WORKDIR, MULTI_NONE, MULTI_APPEND
use Prgm_File_Groups, only: Grp_GeoData

implicit none
private
public :: CcsdtFileEntries

type(FileEntry), parameter :: CcsdtFileEntries(12+size(Grp_GeoData)) = &
  [FileEntry('CCSDTINP','$Project.Ccsdt.Input',BASE_WORKDIR,Multi=MULTI_NONE, &
             Readable=.true.,Writable=.true.,Save=.false.,Move=.false.,Purge=.false.,FastDir=.false.,Lustre=.false.), &
   FileEntry('JOBIPH','$Project$SubProject.JobIph',BASE_WORKDIR,Multi=MULTI_NONE, &
             Readable=.true.,Writable=.false.,Save=.false.,Move=.false.,Purge=.false.,FastDir=.false.,Lustre=.false.), &
   FileEntry('TEMPDA','TEMPDA',BASE_WORKDIR,Multi=MULTI_APPEND, &
             Readable=.true.,Writable=.true.,Save=.false.,Move=.false.,Purge=.true.,FastDir=.false.,Lustre=.false.), &
   FileEntry('Temp','Temp',BASE_WORKDIR,Multi=MULTI_APPEND, &
             Readable=.true.,Writable=.true.,Save=.false.,Move=.false.,Purge=.true.,FastDir=.false.,Lustre=.false.), &
   FileEntry('T3VVVO','$Project.T3VVVO',BASE_WORKDIR,Multi=MULTI_NONE, &
             Readable=.true.,Writable=.true.,Save=.false.,Move=.false.,Purge=.false.,FastDir=.false.,Lustre=.false.), &
   FileEntry('TRAONE','$Project.TraOne',BASE_WORKDIR,Multi=MULTI_NONE, &
             Readable=.true.,Writable=.true.,Save=.false.,Move=.false.,Purge=.false.,FastDir=.false.,Lustre=.false.), &
   FileEntry('TRAINT','$Project.TraInt',BASE_WORKDIR,Multi=MULTI_APPEND, &
             Readable=.true.,Writable=.true.,Save=.false.,Move=.false.,Purge=.false.,FastDir=.false.,Lustre=.false.), &
   FileEntry('INPDAT','$Project.InpDat',BASE_WORKDIR,Multi=MULTI_NONE, &
             Readable=.true.,Writable=.true.,Save=.false.,Move=.false.,Purge=.false.,FastDir=.false.,Lustre=.false.), &
   FileEntry('INTA','$Project.IntA',BASE_WORKDIR,Multi=MULTI_APPEND, &
             Readable=.true.,Writable=.true.,Save=.false.,Move=.false.,Purge=.false.,FastDir=.false.,Lustre=.false.), &
   FileEntry('INTSTA','$Project.IntSTA',BASE_WORKDIR,Multi=MULTI_NONE, &
             Readable=.true.,Writable=.true.,Save=.false.,Move=.false.,Purge=.false.,FastDir=.false.,Lustre=.false.), &
   FileEntry('TEMP000','$Project.CCtemp',BASE_WORKDIR,Multi=MULTI_NONE, &
             Readable=.true.,Writable=.true.,Save=.false.,Move=.false.,Purge=.true.,FastDir=.false.,Lustre=.false.), &
   FileEntry('RSTART','$Project.CCampl',BASE_WORKDIR,Multi=MULTI_NONE, &
             Readable=.true.,Writable=.true.,Save=.false.,Move=.false.,Purge=.false.,FastDir=.false.,Lustre=.false.), &
   Grp_GeoData]

end module Ccsdt_File_Map
