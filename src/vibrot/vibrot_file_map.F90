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

module Vibrot_File_Map

use Prgm_File_Types, only: FileEntry, FE, BASE_WORKDIR

implicit none
private
public :: VibrotFileEntries

contains

function VibrotFileEntries() result(A)
  type(FileEntry), allocatable :: A(:)

  A = [FE('VIBROINP','$Project.Vibrot.Input','rwi',BASE_WORKDIR), &
       FE('VIBWVS','$Project.VibWvs','rws',BASE_WORKDIR), &
       FE('VIBWVS1','$Project.VibWvs1','rw',BASE_WORKDIR), &
       FE('VIBWVS2','$Project.VibWvs2','rw',BASE_WORKDIR), &
       FE('VIBPLT','$Project.VibPlt','rws*',BASE_WORKDIR)]
end function VibrotFileEntries

end module Vibrot_File_Map
