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

module Gateway_File_Map

use Prgm_File_Types, only: FileEntry, BASE_WORKDIR, BASE_GEODIR, MULTI_NONE, MULTI_APPEND, MULTI_INSERT
use Prgm_File_Groups, only: Grp_EspfFiles, Grp_GeoCommon, Grp_GeoData, Grp_RysFiles, Grp_SewInts
# ifdef _HAVE_EXTRA_
use Prgm_File_Groups, only: Grp_FindSym
# endif

implicit none
private
public :: GatewayFileEntries

type(FileEntry), parameter :: GatewayFileEntries(12+size(Grp_SewInts)+size(Grp_RysFiles)+size(Grp_GeoCommon) &
                                                 +size(Grp_GeoData)+size(Grp_EspfFiles) &
# ifdef _HAVE_EXTRA_
                                                 +size(Grp_FindSym) &
# endif
                                                 ) = &
  [FileEntry('GATEWINP','$Project.Gateway.Input',BASE_WORKDIR,Multi=MULTI_NONE, &
             Readable=.true.,Writable=.true.,Save=.false.,Move=.false.,Purge=.false.,FastDir=.false.,Lustre=.false.), &
   FileEntry('ONEINT','$Project.OneInt',BASE_WORKDIR,Multi=MULTI_APPEND, &
             Readable=.true.,Writable=.true.,Save=.false.,Move=.false.,Purge=.false.,FastDir=.false.,Lustre=.false.), &
   FileEntry('RICDLIB','$Project.RICDLib',BASE_WORKDIR,Multi=MULTI_NONE, &
             Readable=.true.,Writable=.true.,Save=.true.,Move=.false.,Purge=.false.,FastDir=.false.,Lustre=.false.), &
   Grp_SewInts,Grp_RysFiles,Grp_GeoCommon,Grp_GeoData, &
   FileEntry('GEOIN','Geo.input',BASE_GEODIR,Multi=MULTI_NONE, &
             Readable=.true.,Writable=.true.,Save=.false.,Move=.false.,Purge=.false.,FastDir=.false.,Lustre=.false.), &
   FileEntry('GEOINP','$Project.Geo.inp',BASE_GEODIR,Multi=MULTI_INSERT, &
             Readable=.true.,Writable=.true.,Save=.false.,Move=.false.,Purge=.false.,FastDir=.false.,Lustre=.false.), &
   FileEntry('HYPINP','$Project.stdin',BASE_GEODIR,Multi=MULTI_NONE, &
             Readable=.true.,Writable=.true.,Save=.false.,Move=.false.,Purge=.false.,FastDir=.false.,Lustre=.false.), &
   FileEntry('JOBLST','joblist.txt',BASE_WORKDIR,Multi=MULTI_NONE, &
             Readable=.true.,Writable=.true.,Save=.false.,Move=.false.,Purge=.false.,FastDir=.false.,Lustre=.false.), &
   FileEntry('NQGRID','$Project.NqGrid',BASE_WORKDIR,Multi=MULTI_NONE, &
             Readable=.true.,Writable=.true.,Save=.false.,Move=.false.,Purge=.false.,FastDir=.false.,Lustre=.false.), &
   FileEntry('COORD','coord.inp',BASE_WORKDIR,Multi=MULTI_NONE, &
             Readable=.true.,Writable=.true.,Save=.false.,Move=.false.,Purge=.false.,FastDir=.false.,Lustre=.false.), &
# ifdef _HAVE_EXTRA_
   Grp_FindSym, &
# endif
   FileEntry('constraints','$Project.cns',BASE_GEODIR,Multi=MULTI_NONE, &
             Readable=.true.,Writable=.true.,Save=.false.,Move=.false.,Purge=.false.,FastDir=.false.,Lustre=.false.), &
   FileEntry('UDC.Gateway','$Project.Udc.gateway',BASE_WORKDIR,Multi=MULTI_NONE, &
             Readable=.true.,Writable=.true.,Save=.false.,Move=.false.,Purge=.false.,FastDir=.false.,Lustre=.false.), &
   FileEntry('UDC.NG','$Project.Udc.NG',BASE_WORKDIR,Multi=MULTI_NONE, &
             Readable=.true.,Writable=.true.,Save=.false.,Move=.false.,Purge=.false.,FastDir=.false.,Lustre=.false.), &
   Grp_EspfFiles]

end module Gateway_File_Map
