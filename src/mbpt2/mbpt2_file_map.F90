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

module Mbpt2_File_Map

use Prgm_File_Types, only: FileEntry, FE, BASE_WORKDIR
use Prgm_File_Groups, only: Grp_AOInts, Grp_ChoInts, Grp_GeoData, Grp_MoldenFiles, Grp_Mp2RiDens, Grp_Orbitals

implicit none
private
public :: Mbpt2FileEntries

contains

function Mbpt2FileEntries() result(A)
  type(FileEntry), allocatable :: A(:)

  A = [FE('MBPT2INP','$Project.Mbpt2.Input','rwi',BASE_WORKDIR), &
       Grp_AOInts(),Grp_ChoInts(),Grp_Mp2RiDens(), &
       FE('MPPROP','$Project.MpProp','rw',BASE_WORKDIR), &
       FE('LUHLF','purge.tmp00','rw*p',BASE_WORKDIR), &
       FE('MOLINT','purge.tmp004','rw*p',BASE_WORKDIR), &
       FE('TMPINT','purge.tmp888','rwp',BASE_WORKDIR), &
       FE('LTRA','$Project.LTra','rw*p',BASE_WORKDIR), &
       FE('LUGAM','$Project.LuGam','rw',BASE_WORKDIR), &
       FE('TMPBIN','$Project.TmpBin','rw*p',BASE_WORKDIR), &
       Grp_Orbitals(),Grp_MoldenFiles(), &
       FE('TMPV','$Project.TmpV','rw*p',BASE_WORKDIR), &
       FE('REMEZ','$Project.Remez.txt','rwt',BASE_WORKDIR), &
       Grp_GeoData()]
end function Mbpt2FileEntries

end module Mbpt2_File_Map
