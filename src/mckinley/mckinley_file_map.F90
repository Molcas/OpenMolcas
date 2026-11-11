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

module Mckinley_File_Map

use Prgm_File_Types, only: FileEntry, FE, BASE_WORKDIR
use Prgm_File_Groups, only: Grp_RysFiles

implicit none
private
public :: MckinleyFileEntries

contains

function MckinleyFileEntries() result(A)
  type(FileEntry), allocatable :: A(:)

  A = [FE('MCKININP','$Project.Mckinley.Input','rwi',BASE_WORKDIR), &
       FE('ONEINT','$Project.OneInt','rw*',BASE_WORKDIR), &
       Grp_RysFiles(), &
       FE('MCKINT','$Project.MckInt','rw',BASE_WORKDIR), &
       FE('SEWARINP','$Project.Seward.Input','rwi',BASE_WORKDIR), &
       FE('SCFINP','$Project.Scf.Input','rwi',BASE_WORKDIR), &
       FE('ESPFINP','$Project.Espf.Input','rwi',BASE_WORKDIR), &
       FE('RASSCINP','$Project.Rasscf.Input','rwi',BASE_WORKDIR), &
       FE('MCPDFINP','$Project.Mcpdft.Input','rwi',BASE_WORKDIR), &
       FE('CASPTINP','$Project.Caspt2.Input','rwi',BASE_WORKDIR), &
       FE('CCSDTINP','$Project.Ccsdt.Input','rwi',BASE_WORKDIR), &
       FE('MBPT2INP','$Project.Mbpt2.Input','rwi',BASE_WORKDIR)]
end function MckinleyFileEntries

end module Mckinley_File_Map
