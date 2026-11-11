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

module Genano_File_Map

use Prgm_File_Types, only: FileEntry, FE, BASE_WORKDIR

implicit none
private
public :: GenanoFileEntries

contains

function GenanoFileEntries() result(A)
  type(FileEntry), allocatable :: A(:)

  A = [FE('GENANINP','$Project.Genano.Input','rwi',BASE_WORKDIR), &
       FE('PROJ','$Project.Proj','rw',BASE_WORKDIR), &
       FE('ANO','$Project.Ano','rws',BASE_WORKDIR), &
       FE('FIG','$Project.Fig','rws',BASE_WORKDIR)]
end function GenanoFileEntries

end module Genano_File_Map
