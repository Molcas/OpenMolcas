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

module Seward_File_Map

use Prgm_File_Types, only: FileEntry, FE, BASE_WORKDIR
use Prgm_File_Groups, only: Grp_AOInts, Grp_ChoFiles, Grp_ChoInts, Grp_ChoTmpFiles, Grp_DkhFiles, &
                            Grp_MoldenFiles, Grp_Orbitals, Grp_RysFiles, Grp_SewInts, Grp_WfnFiles
# ifdef _HAVE_EXTRA_
use Prgm_File_Groups, only: Grp_FindSym
# endif

implicit none
private
public :: SewardFileEntries

contains

function SewardFileEntries() result(A)
  type(FileEntry), allocatable :: A(:)

  A = [FE('SEWARINP','$Project.Seward.Input','rwi',BASE_WORKDIR), &
       Grp_AOInts(),Grp_ChoInts(),Grp_SewInts(),Grp_RysFiles(),Grp_MoldenFiles(),Grp_WfnFiles(), &
       Grp_Orbitals(),Grp_ChoFiles(),Grp_ChoTmpFiles(),Grp_DkhFiles(), &
       FE('NQGRID','$Project.NqGrid','rw',BASE_WORKDIR), &
# ifdef _HAVE_EXTRA_
       Grp_FindSym(), &
# endif
       FE('UDC.Saddle','$Project.Udc.saddle','rw',BASE_WORKDIR), &
       FE('RUNREAC','$Project.Reac.RunFile','rw',BASE_WORKDIR), &
       FE('RUNPROD','$Project.Prod.RunFile','rw',BASE_WORKDIR), &
       FE('TMPPRP','purge.TmpPrp','rwp',BASE_WORKDIR)]
end function SewardFileEntries

end module Seward_File_Map
