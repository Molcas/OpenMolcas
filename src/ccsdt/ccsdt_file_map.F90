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

use Prgm_File_Types, only: FileEntry, FE, BASE_WORKDIR
use Prgm_File_Groups, only: Grp_GeoData

implicit none
private
public :: CcsdtFileEntries

contains

function CcsdtFileEntries() result(A)
  type(FileEntry), allocatable :: A(:)

      A = [FE('CCSDTINP','$Project.Ccsdt.Input','rwi',BASE_WORKDIR), &
           FE('JOBIPH','$Project$SubProject.JobIph','ro',BASE_WORKDIR), &
           FE('TEMPDA','TEMPDA','rw*p',BASE_WORKDIR), &
           FE('Temp','Temp','rw*p',BASE_WORKDIR), &
           FE('T3VVVO','$Project.T3VVVO','rw',BASE_WORKDIR), &
           FE('TRAONE','$Project.TraOne','rw',BASE_WORKDIR), &
           FE('TRAINT','$Project.TraInt','rw*',BASE_WORKDIR), &
           FE('INPDAT','$Project.InpDat','rw',BASE_WORKDIR), &
           FE('INTA','$Project.IntA','rw*',BASE_WORKDIR), &
           FE('INTSTA','$Project.IntSTA','rw',BASE_WORKDIR), &
           FE('TEMP000','$Project.CCtemp','rwp',BASE_WORKDIR), &
           FE('RSTART','$Project.CCampl','rw',BASE_WORKDIR), &
           Grp_GeoData()]
end function CcsdtFileEntries

end module Ccsdt_File_Map
