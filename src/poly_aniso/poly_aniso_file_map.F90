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

module PolyAniso_File_Map

use Prgm_File_Types, only: FileEntry, FE, BASE_WORKDIR
use Prgm_File_Groups, only: Grp_AnisoPlots, Grp_WfnFiles

implicit none
private
public :: PolyAnisoFileEntries

contains

function PolyAnisoFileEntries() result(A)
  type(FileEntry), allocatable :: A(:)

  A = [FE('POLYINP','$Project.Poly.Input','rwi',BASE_WORKDIR), &
       FE('SITE01','$Project.Aniso','ro*',BASE_WORKDIR), &
       FE('SITE02','$Project.NoFile','ro',BASE_WORKDIR), &
       FE('SITE03','$Project.NoFile','ro',BASE_WORKDIR), &
       FE('SITE04','$Project.NoFile','ro',BASE_WORKDIR), &
       FE('SITE05','$Project.NoFile','ro',BASE_WORKDIR), &
       FE('SITE06','$Project.NoFile','ro',BASE_WORKDIR), &
       FE('SITE07','$Project.NoFile','ro',BASE_WORKDIR), &
       FE('SITE08','$Project.NoFile','ro',BASE_WORKDIR), &
       FE('SITE09','$Project.NoFile','ro',BASE_WORKDIR), &
       FE('SITE10','$Project.NoFile','ro',BASE_WORKDIR), &
       FE('SITE11','$Project.NoFile','ro',BASE_WORKDIR), &
       FE('SITE12','$Project.NoFile','ro',BASE_WORKDIR), &
       FE('SITE13','$Project.NoFile','ro',BASE_WORKDIR), &
       FE('SITE14','$Project.NoFile','ro',BASE_WORKDIR), &
       FE('SITE15','$Project.NoFile','ro',BASE_WORKDIR), &
       FE('SITE16','$Project.NoFile','ro',BASE_WORKDIR), &
       FE('SITE17','$Project.NoFile','ro',BASE_WORKDIR), &
       FE('SITE18','$Project.NoFile','ro',BASE_WORKDIR), &
       FE('SITE19','$Project.NoFile','ro',BASE_WORKDIR), &
       FE('SITE20','$Project.NoFile','ro',BASE_WORKDIR), &
       Grp_WfnFiles(),Grp_AnisoPlots()]
end function PolyAnisoFileEntries

end module PolyAniso_File_Map
