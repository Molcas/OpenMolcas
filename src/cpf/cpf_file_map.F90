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

use Prgm_File_Types, only: BASE_WORKDIR, FileEntry, MULTI_APPEND
use Prgm_File_Groups, only: Grp_Orbitals

implicit none
private
public :: CpfFileEntries

! Only the attributes that differ from the defaults are given. The defaults
! (see Prgm_File_Types) are: Multi=MULTI_NONE, Readable=.true., Writable=.true.,
! Copy=.false., Move=.false., Purge=.false., FastDir=.false., Lustre=.false.
type(FileEntry), parameter :: CpfFileEntries(10+size(Grp_Orbitals)) = &
                              [FileEntry('CPFINP','$Project.Cpf.Input',BASE_WORKDIR), &
                               Grp_Orbitals, &
                               FileEntry('TRAINT','$Project.TraInt',BASE_WORKDIR,Multi=MULTI_APPEND,Writable=.false.), &
                               FileEntry('TRAONE','$Project.TraOne',BASE_WORKDIR,Writable=.false.), &
                               FileEntry('ONEINT','$Project.OneInt',BASE_WORKDIR,Writable=.false.), &
                               FileEntry('CIGUGA','$Project.CiGuga',BASE_WORKDIR,Writable=.false.), &
                               FileEntry('CPFVECT','$Project.CpfVect',BASE_WORKDIR), &
                               FileEntry('TIABIJ','purge.TIabij',BASE_WORKDIR,Multi=MULTI_APPEND,Purge=.true.), &
                               FileEntry('TIABCI','purge.TIabci',BASE_WORKDIR,Multi=MULTI_APPEND,Purge=.true.), &
                               FileEntry('TIABCD','purge.TIabcd',BASE_WORKDIR,Multi=MULTI_APPEND,Purge=.true.), &
                               FileEntry('FT','purge.ft',BASE_WORKDIR,Multi=MULTI_APPEND,Purge=.true.)]

end module Cpf_File_Map
