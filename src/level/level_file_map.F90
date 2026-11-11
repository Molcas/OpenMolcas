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

module Level_File_Map

use Prgm_File_Types, only: FileEntry, FE, BASE_WORKDIR

implicit none
private
public :: LevelFileEntries

contains

function LevelFileEntries() result(A)
  type(FileEntry), allocatable :: A(:)

  A = [FE('LEVELINP','$Project.Level.Input','rwi',BASE_WORKDIR), &
       FE('LEVEL6','$Project.Level.6','rws',BASE_WORKDIR), &
       FE('LEVEL7','$Project.Level.7','rws',BASE_WORKDIR), &
       FE('LEVEL8','$Project.Level.8','rws',BASE_WORKDIR), &
       FE('LEVEL9','$Project.Level.9','rws',BASE_WORKDIR), &
       FE('LEVEL10','$Project.Level.10','rws',BASE_WORKDIR), &
       FE('LEVEL11','$Project.Level.11','rws',BASE_WORKDIR), &
       FE('LEVEL25','$Project.Level.25','rws',BASE_WORKDIR), &
       FE('LEVEL26','$Project.Level.26','rws',BASE_WORKDIR)]

end function LevelFileEntries

end module Level_File_Map
