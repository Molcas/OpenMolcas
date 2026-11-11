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

module Motra_File_Map

use Prgm_File_Types, only: FileEntry, FE, BASE_WORKDIR
use Prgm_File_Groups, only: Grp_AOInts, Grp_ChoInts

implicit none
private
public :: MotraFileEntries

contains

function MotraFileEntries() result(A)
  type(FileEntry), allocatable :: A(:)

  A = [FE('MOTRAINP','$Project.Motra.Input','rwi',BASE_WORKDIR), &
       Grp_AOInts(),Grp_ChoInts(), &
       FE('JOBIPH','$Project$SubProject.JobIph','ro',BASE_WORKDIR), &
       FE('TRAONE','$Project.TraOne','rw',BASE_WORKDIR), &
       FE('TRAINT','$Project.TraInt','rw*',BASE_WORKDIR), &
       FE('TEMP','purge.tmp00','rw*p',BASE_WORKDIR)]
end function MotraFileEntries

end module Motra_File_Map
