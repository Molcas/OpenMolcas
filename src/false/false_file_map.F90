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

module False_File_Map

use Prgm_File_Types, only: FileEntry, FE, BASE_WORKDIR
use Prgm_File_Groups, only: Grp_GradFiles

implicit none
private
public :: FalseFileEntries

contains

function FalseFileEntries() result(A)
  type(FileEntry), allocatable :: A(:)

      A = [FE('FALSEINP','$Project.False.Input','roi',BASE_WORKDIR), &
           FE('INPUT','$Project.false.in','rw',BASE_WORKDIR), &
           FE('OUTPUT','$Project.false.out','ro',BASE_WORKDIR), &
           Grp_GradFiles()]
end function FalseFileEntries

end module False_File_Map
