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

module Mrci_File_Map

use Prgm_File_Types, only: FileEntry, FE, BASE_WORKDIR

implicit none
private
public :: MrciFileEntries

contains

function MrciFileEntries() result(A)
  type(FileEntry), allocatable :: A(:)

  A = [FE('MRCIINP','$Project.Mrci.Input','rwi',BASE_WORKDIR), &
       FE('TRAINT','$Project.TraInt','ro*',BASE_WORKDIR), &
       FE('TRAONE','$Project.TraOne','ro',BASE_WORKDIR), &
       FE('ONEINT','$Project.OneInt','ro*',BASE_WORKDIR), &
       FE('CIGUGA','$Project.CiGuga','ro',BASE_WORKDIR), &
       FE('MRCIVECT','$Project.MrciVect','rw',BASE_WORKDIR), &
       FE('CIORB01','$Project.CiOrb','rw',BASE_WORKDIR), &
       FE('TIABIJ','purge.TIabij','rw*',BASE_WORKDIR), &
       FE('TIABCI','purge.TIabci','rw*',BASE_WORKDIR), &
       FE('TIABCD','purge.TIabcd','rw*',BASE_WORKDIR), &
       FE('FT','purge.ft','rw*p',BASE_WORKDIR)]
end function MrciFileEntries

end module Mrci_File_Map
