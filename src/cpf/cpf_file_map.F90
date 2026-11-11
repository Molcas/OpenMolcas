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

module Cpf_File_Map

use Prgm_File_Types, only: FileEntry, FE, BASE_WORKDIR
use Prgm_File_Groups, only: Grp_Orbitals

implicit none
private
public :: CpfFileEntries

contains

function CpfFileEntries() result(A)
  type(FileEntry), allocatable :: A(:)

      A = [FE('CPFINP','$Project.Cpf.Input','rwi',BASE_WORKDIR), &
           Grp_Orbitals(), &
           FE('TRAINT','$Project.TraInt','ro*',BASE_WORKDIR), &
           FE('TRAONE','$Project.TraOne','ro',BASE_WORKDIR), &
           FE('ONEINT','$Project.OneInt','ro',BASE_WORKDIR), &
           FE('CIGUGA','$Project.CiGuga','ro',BASE_WORKDIR), &
           FE('CPFVECT','$Project.CpfVect','rw',BASE_WORKDIR), &
           FE('TIABIJ','purge.TIabij','rw*p',BASE_WORKDIR), &
           FE('TIABCI','purge.TIabci','rw*p',BASE_WORKDIR), &
           FE('TIABCD','purge.TIabcd','rw*p',BASE_WORKDIR), &
           FE('FT','purge.ft','rw*p',BASE_WORKDIR)]
end function CpfFileEntries

end module Cpf_File_Map
