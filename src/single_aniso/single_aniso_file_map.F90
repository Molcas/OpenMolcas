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

module Single_Aniso_File_Map

use Prgm_File_Types, only: BASE_WORKDIR, FileEntry
use Prgm_File_Groups, only: Grp_AnisoPlots

implicit none
private
public :: SingleAnisoFileEntries

! Only the attributes that differ from the defaults are given. The defaults
! (see Prgm_File_Types) are: Multi=MULTI_NONE, Readable=.true., Writable=.true.,
! Copy=.false., Move=.false., Purge=.false., FastDir=.false., Lustre=.false.
type(FileEntry), parameter :: SingleAnisoFileEntries(4+size(Grp_AnisoPlots)) = &
                              [FileEntry('SINGLEINP','$Project.Single_aniso.Input',BASE_WORKDIR), &
                               FileEntry('POLYFILE','$Project.bin.aniso',BASE_WORKDIR,Copy=.true.), &
                               FileEntry('ANISOFILE','$Project.aniso',BASE_WORKDIR,Copy=.true.), &
                               FileEntry('ANISOINPUT','$Project.old.aniso',BASE_WORKDIR,Copy=.true.), &
                               Grp_AnisoPlots]

end module Single_Aniso_File_Map
