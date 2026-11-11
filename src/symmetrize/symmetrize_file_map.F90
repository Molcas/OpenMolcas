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

module Symmetrize_File_Map

use Prgm_File_Types, only: FileEntry, FE, BASE_WORKDIR

implicit none
private
public :: SymmetrizeFileEntries

contains

function SymmetrizeFileEntries() result(A)
  type(FileEntry), allocatable :: A(:)

  A = [FE('SYMMEINP','$Project.Symmetrize.Input','rwi',BASE_WORKDIR), &
       FE('ONEINT','$Project.OneInt','rw*',BASE_WORKDIR), &
       FE('MSYMOUT','$Project.msym','rws',BASE_WORKDIR), &
       FE('MSYMAORB','$Project$SubProject.MSymAOrb','rws',BASE_WORKDIR), &
       FE('MSYMMORB','$Project$SubProject.MSymMOrb','rws',BASE_WORKDIR), &
       FE('MSYMH5','$Project$SubProject.msym.h5','rws',BASE_WORKDIR)]
end function SymmetrizeFileEntries

end module Symmetrize_File_Map
