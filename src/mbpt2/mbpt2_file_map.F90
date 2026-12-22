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

module Mbpt2_File_Map

use Prgm_File_Types, only: BASE_WORKDIR, FileEntry, MULTI_APPEND
use Prgm_File_Groups, only: Grp_AOInts, Grp_ChoInts, Grp_EspfFiles, Grp_GeoData, Grp_MoldenFiles, Grp_Mp2RiDens, Grp_Orbitals, &
                            Grp_RysFiles

implicit none
private
public :: Mbpt2FileEntries

! Only the attributes that differ from the defaults are given. The defaults
! (see Prgm_File_Types) are: Multi=MULTI_NONE, Readable=.true., Writable=.true.,
! Copy=.false., Move=.false., Purge=.false., FastDir=.false., Lustre=.false.
type(FileEntry), parameter :: Mbpt2FileEntries(10+size(Grp_AOInts)+size(Grp_ChoInts)+size(Grp_Mp2RiDens) &
                                               +size(Grp_Orbitals)+size(Grp_MoldenFiles)+size(Grp_EspfFiles) &
                                               +size(Grp_GeoData)+size(Grp_RysFiles)) = &
                              [FileEntry('MBPT2INP','$Project.Mbpt2.Input',BASE_WORKDIR), &
                               Grp_AOInts,Grp_ChoInts,Grp_Mp2RiDens, &
                               FileEntry('MPPROP','$Project.MpProp',BASE_WORKDIR), &
                               FileEntry('LUHLF','purge.tmp00',BASE_WORKDIR,Multi=MULTI_APPEND,Purge=.true.), &
                               FileEntry('MOLINT','purge.tmp004',BASE_WORKDIR,Multi=MULTI_APPEND,Purge=.true.), &
                               FileEntry('TMPINT','purge.tmp888',BASE_WORKDIR,Purge=.true.), &
                               FileEntry('LTRA','$Project.LTra',BASE_WORKDIR,Multi=MULTI_APPEND,Purge=.true.), &
                               FileEntry('LUGAM','$Project.LuGam',BASE_WORKDIR), &
                               FileEntry('TMPBIN','$Project.TmpBin',BASE_WORKDIR,Multi=MULTI_APPEND,Purge=.true.), &
                               Grp_Orbitals,Grp_MoldenFiles, &
                               FileEntry('TMPV','$Project.TmpV',BASE_WORKDIR,Multi=MULTI_APPEND,Purge=.true.), &
                               FileEntry('REMEZ','$Project.Remez.txt',BASE_WORKDIR), &
                               Grp_EspfFiles,Grp_GeoData,Grp_RysFiles]

end module Mbpt2_File_Map
