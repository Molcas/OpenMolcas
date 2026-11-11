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

use Prgm_File_Types, only: FileEntry, FE, BASE_WORKDIR
use Prgm_File_Groups, only: Grp_ChoFiles, Grp_ChoInts, Grp_EspfFiles, Grp_GradFiles, Grp_McpdftFiles, Grp_Mp2RiDens, &
                            Grp_RysFiles

implicit none
private
public :: AlaskaFileEntries

contains

function AlaskaFileEntries() result(A)
  type(FileEntry), allocatable :: A(:)

      A = [FE('ALASKINP','$Project.Alaska.Input','rwi',BASE_WORKDIR), &
           FE('ONEINT','$Project.OneInt','rw*',BASE_WORKDIR), &
           Grp_ChoInts(),Grp_ChoFiles(),Grp_Mp2RiDens(),Grp_RysFiles(), &
           FE('GAMMAS','$Project.Gammas','rw*',BASE_WORKDIR), &
           FE('NQGRID','$Project.NqGrid','rw',BASE_WORKDIR), &
           FE('GV.off','$Project.GV.off','rw',BASE_WORKDIR), &
           FE('GV1.off','$Project.GV1.off','rw',BASE_WORKDIR), &
           Grp_GradFiles(),Grp_EspfFiles(),Grp_McpdftFiles(), &
           FE('CVEC','$Project.CfVec','rw*p',BASE_WORKDIR), &
           FE('CHTV','$Project.ChTV','rw*',BASE_WORKDIR), &
           FE('LUGAM','$Project.LuGam','rw',BASE_WORKDIR), &
           FE('CHTA','$Project.ChTA','rw*',BASE_WORKDIR), &
           FE('CHTB','$Project.ChTB','rw*',BASE_WORKDIR), &
           FE('CHTC','$Project.ChTC','rw*',BASE_WORKDIR), &
           FE('CVEA','$Project.CfVeA','rw*p',BASE_WORKDIR), &
           FE('CVEB','$Project.CfVeB','rw*p',BASE_WORKDIR), &
           FE('CVED','$Project.CfVeD','rw*p',BASE_WORKDIR), &
           FE('AMP2V','$Project.AMP2V','rw*',BASE_WORKDIR), &
           FE('BMP2V','$Project.BMP2V','rw*',BASE_WORKDIR), &
           FE('LUCMOPT2','CMOPT2','ro',BASE_WORKDIR)]
end function AlaskaFileEntries

end module Alaska_File_Map
