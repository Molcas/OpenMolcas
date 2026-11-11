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

module Qmstat_File_Map

use Prgm_File_Types, only: FileEntry, FE, BASE_WORKDIR

implicit none
private
public :: QmstatFileEntries

contains

function QmstatFileEntries() result(A)
  type(FileEntry), allocatable :: A(:)

  A = [FE('QMSTAINP','$Project.Qmstat.Input','rwi',BASE_WORKDIR), &
       FE('ONEINT','$Project.OneInt','ro*',BASE_WORKDIR), &
       FE('WRUNFIL','$Molcas_SolvDir/$Molcas_Solvent.RunFile','ro'), &
       FE('AVEORB','$Project.AveOrb','rw',BASE_WORKDIR), &
       FE('SOLORB','$Molcas_SolvDir/$Molcas_Solvent.ScfOrb','ro'), &
       FE('TRAINT','$Project.TraInt','ro',BASE_WORKDIR), &
       FE('TRAONE','$Project.TraOne','ro',BASE_WORKDIR), &
       FE('MPPROP','$Project.MpProp','ro',BASE_WORKDIR), &
       FE('DIFFPR','$Project.DiffPr','ro',BASE_WORKDIR), &
       FE('RASSIM','$Project.ToFile','ro',BASE_WORKDIR), &
       FE('EIGV','$Project.EigV','ro',BASE_WORKDIR), &
       FE('TDMSCR','$Project.TdmScr','rw',BASE_WORKDIR), &
       FE('ADDON1','$Project.AddOn1','ro',BASE_WORKDIR), &
       FE('ADDON2','$Project.AddOn2','ro',BASE_WORKDIR), &
       FE('ADDON3','$Project.AddOn3','ro',BASE_WORKDIR), &
       FE('JOB','$Project.Job','ro*',BASE_WORKDIR), &
       FE('GAMORB','$Project.GamO','rw',BASE_WORKDIR), &
       FE('STFIL','$Molcas_OldDir/startfil','rw*'), &
       FE('SAFIL','$Molcas_OldDir/sampfil','rw*'), &
       FE('EXTRA','$Project.SimEx','rws*',BASE_WORKDIR), &
       FE('AVENUC','$Project.FieldNuc','rw',BASE_WORKDIR)]
end function QmstatFileEntries

end module Qmstat_File_Map
