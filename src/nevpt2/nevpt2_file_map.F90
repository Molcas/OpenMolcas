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

module Nevpt2_File_Map

use Prgm_File_Types, only: FileEntry, FE, BASE_WORKDIR
use Prgm_File_Groups, only: Grp_AOInts, Grp_WfnFiles

implicit none
private
public :: Nevpt2FileEntries

contains

function Nevpt2FileEntries() result(A)
  type(FileEntry), allocatable :: A(:)

  A = [FE('NEVPTINP','$Project.Nevpt2.Input','rwi',BASE_WORKDIR), &
       Grp_AOInts(),Grp_WfnFiles(), &
       FE('JOBIPH','$Project$SubProject.JobIph','rw',BASE_WORKDIR)]
end function Nevpt2FileEntries

end module Nevpt2_File_Map
