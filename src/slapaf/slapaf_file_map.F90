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

module Slapaf_File_Map

use Prgm_File_Types, only: FileEntry, FE, BASE_WORKDIR
use Prgm_File_Groups, only: Grp_EspfFiles, Grp_FreqFiles, Grp_GradFiles, Grp_MoldenFiles, Grp_SlapafFiles

implicit none
private
public :: SlapafFileEntries

contains

function SlapafFileEntries() result(A)
  type(FileEntry), allocatable :: A(:)

  A = [FE('SLAPAINP','$Project.Slapaf.Input','rwi',BASE_WORKDIR), &
       Grp_GradFiles(),Grp_EspfFiles(),Grp_SlapafFiles(),Grp_MoldenFiles(),Grp_FreqFiles(), &
       FE('STRUCTURE','$Project$SubProject.structure','rwst',BASE_WORKDIR), &
       FE('UNSYM','$Project.UnSym','rw',BASE_WORKDIR), &
       FE('RUNREAC','$Project.Reac.RunFile','rw',BASE_WORKDIR), &
       FE('RUNPROD','$Project.Prod.RunFile','rw',BASE_WORKDIR), &
       FE('SLAPAFCHK','$Project$SubProject.slapaf.h5','rws.',BASE_WORKDIR)]
end function SlapafFileEntries

end module Slapaf_File_Map
