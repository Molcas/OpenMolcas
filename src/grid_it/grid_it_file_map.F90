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

module GridIt_File_Map

use Prgm_File_Types, only: FileEntry, FE, BASE_WORKDIR
use Prgm_File_Groups, only: Grp_Orbitals

implicit none
private
public :: GridItFileEntries

contains

function GridItFileEntries() result(A)
  type(FileEntry), allocatable :: A(:)

  A = [FE('GRID_INP','$Project.Grid_it.Input','roi',BASE_WORKDIR), &
       FE('ONEINT','$Project.OneInt','ro*',BASE_WORKDIR), &
       FE('M2MSI','$Project.grid','rwsg',BASE_WORKDIR), &
       FE('AM2MSI','$Project.a.grid','rwsg',BASE_WORKDIR), &
       FE('BM2MSI','$Project.b.grid','rwsg',BASE_WORKDIR), &
       FE('LUSCUS','$Project.lus','rwsg',BASE_WORKDIR), &
       FE('AM2L','$Project.a.lus','rwsg',BASE_WORKDIR), &
       FE('BM2L','$Project.b.lus','rwsg',BASE_WORKDIR), &
       FE('CHARGEFILE','$Project.Charge','rw',BASE_WORKDIR), &
       Grp_Orbitals()]
end function GridItFileEntries

end module GridIt_File_Map
