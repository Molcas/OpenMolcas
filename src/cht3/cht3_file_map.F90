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

module Cht3_File_Map

use Prgm_File_Types, only: FileEntry, FE, BASE_WORKDIR
use Prgm_File_Groups, only: Grp_ChoInts, Grp_GeoData

implicit none
private
public :: Cht3FileEntries

contains

function Cht3FileEntries() result(A)
  type(FileEntry), allocatable :: A(:)

      A = [FE('CHT3INP','$Project.Cht3.Input','rwi',BASE_WORKDIR), &
           Grp_ChoInts(), &
           FE('L0vctr','$Project.L0vctr','rw*',BASE_WORKDIR), &
           FE('L1vc','$Project.L1vc','rw*',BASE_WORKDIR), &
           FE('L20','$Project.L20','rw*',BASE_WORKDIR), &
           FE('CD1TMP','$Project.CD1TMP','rw*',BASE_WORKDIR), &
           FE('I0intg','$Project.I0intg','rw*',BASE_WORKDIR), &
           FE('I1in','$Project.I1in','rw*',BASE_WORKDIR), &
           FE('I20','$Project.I20','rw*',BASE_WORKDIR), &
           FE('I30','$Project.I30','rw*',BASE_WORKDIR), &
           FE('T20','$Project.T20','rw*',BASE_WORKDIR), &
           FE('W30','$Project.W30','rw*',BASE_WORKDIR), &
           FE('W40','$Project.W40','rw*',BASE_WORKDIR), &
           FE('X10','$Project.X10','rw*',BASE_WORKDIR), &
           FE('X20','$Project.X20','rw*',BASE_WORKDIR), &
           FE('X30','$Project.X30','rw*',BASE_WORKDIR), &
           FE('RstFil','$Project.RstFil','rw',BASE_WORKDIR), &
           FE('KMATAA','$Project.KMATAA','rw*',BASE_WORKDIR), &
           FE('KMATBA','$Project.KMATBA','rw*',BASE_WORKDIR), &
           FE('LMATAA','$Project.LMATAA','rw*',BASE_WORKDIR), &
           FE('LMATBA','$Project.LMATBA','rw*',BASE_WORKDIR), &
           Grp_GeoData()]
end function Cht3FileEntries

end module Cht3_File_Map
