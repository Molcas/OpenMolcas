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

module Localisation_File_Map

use Prgm_File_Types, only: FileEntry, FE, BASE_WORKDIR
use Prgm_File_Groups, only: Grp_ChoInts, Grp_MoldenFiles, Grp_Orbitals, Grp_WfnFiles

implicit none
private
public :: LocalisationFileEntries

contains

function LocalisationFileEntries() result(A)
  type(FileEntry), allocatable :: A(:)

  A = [FE('LOCALINP','$Project.Localisation.Input','roi',BASE_WORKDIR), &
       FE('ONEINT','$Project.OneInt','ro*',BASE_WORKDIR), &
       Grp_Orbitals(),Grp_WfnFiles(),Grp_MoldenFiles(),Grp_ChoInts()]
end function LocalisationFileEntries

end module Localisation_File_Map
