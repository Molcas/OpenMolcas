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

use Prgm_File_Types, only: FileEntry, FE, BASE_WORKDIR, BASE_GEODIR
use Prgm_File_Groups, only: Grp_EspfFiles, Grp_GeoCommon, Grp_GeoData, Grp_RysFiles, Grp_SewInts
# ifdef _HAVE_EXTRA_
use Prgm_File_Groups, only: Grp_FindSym
# endif

implicit none
private
public :: GatewayFileEntries

contains

function GatewayFileEntries() result(A)
  type(FileEntry), allocatable :: A(:)

  A = [FE('GATEWINP','$Project.Gateway.Input','rwi',BASE_WORKDIR), &
       FE('ONEINT','$Project.OneInt','rw*',BASE_WORKDIR), &
       FE('RICDLIB','$Project.RICDLib','rwst',BASE_WORKDIR), &
       Grp_SewInts(),Grp_RysFiles(),Grp_GeoCommon(),Grp_GeoData(), &
       FE('GEOIN','Geo.input','rw',BASE_GEODIR), &
       FE('GEOINP','$Project.Geo.inp','rw.',BASE_GEODIR), &
       FE('HYPINP','$Project.stdin','rw',BASE_GEODIR), &
       FE('JOBLST','joblist.txt','rw',BASE_WORKDIR), &
       FE('NQGRID','$Project.NqGrid','rw',BASE_WORKDIR), &
       FE('COORD','coord.inp','rwt',BASE_WORKDIR), &
# ifdef _HAVE_EXTRA_
       Grp_FindSym(), &
# endif
       FE('constraints','$Project.cns','rw',BASE_GEODIR), &
       FE('UDC.Gateway','$Project.Udc.gateway','rw',BASE_WORKDIR), &
       FE('UDC.NG','$Project.Udc.NG','rw',BASE_WORKDIR), &
       Grp_EspfFiles()]
end function GatewayFileEntries

end module Gateway_File_Map
