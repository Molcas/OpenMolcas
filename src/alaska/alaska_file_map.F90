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

module Alaska_File_Map

use Prgm_File_Types, only: FileEntry, BASE_WORKDIR, MULTI_APPEND
use Prgm_File_Groups, only: Grp_ChoFiles, Grp_ChoInts, Grp_EspfFiles, Grp_GradFiles, Grp_McpdftFiles, Grp_Mp2RiDens, &
                            Grp_RysFiles

implicit none
private
public :: AlaskaFileEntries

! Only the attributes that differ from the defaults are given. The defaults
! (see Prgm_File_Types) are: Multi=MULTI_NONE, Readable=.true., Writable=.true.,
! Copy=.false., Move=.false., Purge=.false., FastDir=.false., Lustre=.false.
type(FileEntry), parameter :: AlaskaFileEntries(18+size(Grp_ChoInts)+size(Grp_ChoFiles)+size(Grp_Mp2RiDens) &
                                                +size(Grp_RysFiles)+size(Grp_GradFiles)+size(Grp_EspfFiles) &
                                                +size(Grp_McpdftFiles)) = &
                              [FileEntry('ALASKINP','$Project.Alaska.Input',BASE_WORKDIR), &
                               FileEntry('ONEINT','$Project.OneInt',BASE_WORKDIR,Multi=MULTI_APPEND), &
                               Grp_ChoInts,Grp_ChoFiles,Grp_Mp2RiDens,Grp_RysFiles, &
                               FileEntry('GAMMAS','$Project.Gammas',BASE_WORKDIR,Multi=MULTI_APPEND), &
                               FileEntry('NQGRID','$Project.NqGrid',BASE_WORKDIR), &
                               FileEntry('GV.off','$Project.GV.off',BASE_WORKDIR), &
                               FileEntry('GV1.off','$Project.GV1.off',BASE_WORKDIR), &
                               Grp_GradFiles,Grp_EspfFiles,Grp_McpdftFiles, &
                               FileEntry('CVEC','$Project.CfVec',BASE_WORKDIR,Multi=MULTI_APPEND,Purge=.true.), &
                               FileEntry('CHTV','$Project.ChTV',BASE_WORKDIR,Multi=MULTI_APPEND), &
                               FileEntry('LUGAM','$Project.LuGam',BASE_WORKDIR), &
                               FileEntry('CHTA','$Project.ChTA',BASE_WORKDIR,Multi=MULTI_APPEND), &
                               FileEntry('CHTB','$Project.ChTB',BASE_WORKDIR,Multi=MULTI_APPEND), &
                               FileEntry('CHTC','$Project.ChTC',BASE_WORKDIR,Multi=MULTI_APPEND), &
                               FileEntry('CVEA','$Project.CfVeA',BASE_WORKDIR,Multi=MULTI_APPEND,Purge=.true.), &
                               FileEntry('CVEB','$Project.CfVeB',BASE_WORKDIR,Multi=MULTI_APPEND,Purge=.true.), &
                               FileEntry('CVED','$Project.CfVeD',BASE_WORKDIR,Multi=MULTI_APPEND,Purge=.true.), &
                               FileEntry('AMP2V','$Project.AMP2V',BASE_WORKDIR,Multi=MULTI_APPEND), &
                               FileEntry('BMP2V','$Project.BMP2V',BASE_WORKDIR,Multi=MULTI_APPEND), &
                               FileEntry('LUCMOPT2','CMOPT2',BASE_WORKDIR,Writable=.false.)]

end module Alaska_File_Map
