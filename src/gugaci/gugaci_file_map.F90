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

use Prgm_File_Types, only: FileEntry, FE, BASE_WORKDIR

implicit none
private
public :: GugaciFileEntries

contains

function GugaciFileEntries() result(A)
  type(FileEntry), allocatable :: A(:)

  A = [FE('GUGACINP','$Project.Gugaci.Input','roi',BASE_WORKDIR), &
       FE('CIDRT','$Project.CiDrt','ro',BASE_WORKDIR), &
       FE('TRAONE','$Project.TraOne','ro',BASE_WORKDIR), &
       FE('TRAINT','$Project.TraInt','ro',BASE_WORKDIR), &
       FE('ONEINT','$Project.OneInt','ro*',BASE_WORKDIR), &
       FE('CIINT','$Project.FT14F01','rwp',BASE_WORKDIR), &
       FE('CILOOP','$Project.FT15F01','rwp',BASE_WORKDIR), &
       FE('CIDIA','$Project.FT16F01','rwp',BASE_WORKDIR), &
       FE('CIVEC','$Project.CiVec','rw',BASE_WORKDIR), &
       FE('CIDEN','$Project.FT21F01','rw',BASE_WORKDIR), &
       FE('CITV1','$Project.FT25F01','rw*p',BASE_WORKDIR), &
       FE('CITV2','$Project.FT26F01','rw*p',BASE_WORKDIR), &
       FE('CIMO','$Project.CiMO','rw',BASE_WORKDIR)]
end function GugaciFileEntries

end module Gugaci_File_Map
