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

use Prgm_File_Types, only: FileEntry, FE, BASE_WORKDIR

implicit none
private
public :: GugadrtFileEntries

contains

function GugadrtFileEntries() result(A)
  type(FileEntry), allocatable :: A(:)

  A = [FE('GUGADINP','$Project.Gugadrt.Input','ro',BASE_WORKDIR), &
       FE('CIDRT','$Project.CiDrt','rw',BASE_WORKDIR), &
       FE('TRAONE','$Project.TraOne','rw',BASE_WORKDIR), &
       FE('CIMO','$Project.CiMO','rw',BASE_WORKDIR)]
end function GugadrtFileEntries

end module Gugadrt_File_Map
