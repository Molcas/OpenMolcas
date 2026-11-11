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

module SingleAniso_File_Map

use Prgm_File_Types, only: FileEntry, FE, BASE_WORKDIR
use Prgm_File_Groups, only: Grp_AnisoPlots

implicit none
private
public :: SingleAnisoFileEntries

contains

function SingleAnisoFileEntries() result(A)
  type(FileEntry), allocatable :: A(:)

  A = [FE('SINGLEINP','$Project.Single_aniso.Input','rwi',BASE_WORKDIR), &
       FE('POLYFILE','$Project.bin.aniso','rws',BASE_WORKDIR), &
       FE('ANISOFILE','$Project.aniso','rws',BASE_WORKDIR), &
       FE('ANISOINPUT','$Project.old.aniso','rws',BASE_WORKDIR), &
       Grp_AnisoPlots()]
end function SingleAnisoFileEntries

end module SingleAniso_File_Map
