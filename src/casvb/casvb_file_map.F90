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

module Casvb_File_Map

use Prgm_File_Types, only: FileEntry, FE, BASE_WORKDIR
use Prgm_File_Groups, only: Grp_AOInts, Grp_ChoInts, Grp_MoldenFiles, Grp_RasscfFiles, Grp_RysFiles

implicit none
private
public :: CasvbFileEntries

contains

function CasvbFileEntries() result(A)
  type(FileEntry), allocatable :: A(:)

      A = [FE('CASVBINP','$Project.Casvb.Input','rwi',BASE_WORKDIR), &
           Grp_AOInts(),Grp_ChoInts(),Grp_RysFiles(),Grp_MoldenFiles(),Grp_RasscfFiles(), &
           FE('JOBOLD','$Project$SubProject.JobOld','ro',BASE_WORKDIR), &
           FE('JOBIPH','$Project$SubProject.JobIph','rw',BASE_WORKDIR), &
           FE('VBWFN','$Project$SubProject.VbWfn','rw',BASE_WORKDIR)]
end function CasvbFileEntries

end module Casvb_File_Map
