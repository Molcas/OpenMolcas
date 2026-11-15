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

module Mclr_File_Map

use Prgm_File_Types, only: FileEntry, BASE_WORKDIR, MULTI_APPEND
use Prgm_File_Groups, only: Grp_AOInts, Grp_ChoInts, Grp_EspfFiles, Grp_FreqFiles, Grp_MoldenFiles, Grp_Orbitals, &
                            Grp_RysFiles

implicit none
private
public :: MclrFileEntries

! Only the attributes that differ from the defaults are given. The defaults
! (see Prgm_File_Types) are: Multi=MULTI_NONE, Readable=.true., Writable=.true.,
! Copy=.false., Move=.false., Purge=.false., FastDir=.false., Lustre=.false.
type(FileEntry), parameter :: MclrFileEntries(20+size(Grp_AOInts)+size(Grp_ChoInts)+size(Grp_Orbitals) &
                                              +size(Grp_MoldenFiles)+size(Grp_FreqFiles)+size(Grp_EspfFiles) &
                                              +size(Grp_RysFiles)) = &
                              [FileEntry('MCLRINP','$Project.Mclr.Input',BASE_WORKDIR), &
                               Grp_AOInts,Grp_ChoInts, &
                               FileEntry('TEMPCIV','purge.TempCiv',BASE_WORKDIR), &
                               FileEntry('Temp_OutPut','purge.Temp_OutPut',BASE_WORKDIR), &
                               FileEntry('MCKINT','$Project.MckInt',BASE_WORKDIR), &
                               FileEntry('RESP','$Project.Resp',BASE_WORKDIR), &
                               FileEntry('JOBIPH','$Project$SubProject.JobIph',BASE_WORKDIR), &
                               FileEntry('TEMP0','purge.tramo',BASE_WORKDIR,Multi=MULTI_APPEND,Purge=.true.), &
                               FileEntry('REORD','purge.Reord',BASE_WORKDIR), &
                               FileEntry('UNSYM','$Project.UnSym',BASE_WORKDIR,Copy=.true.), &
                               FileEntry('CHTA','$Project.ChTA',BASE_WORKDIR,Multi=MULTI_APPEND), &
                               FileEntry('CHTI','$Project.ChTI',BASE_WORKDIR,Multi=MULTI_APPEND), &
                               FileEntry('CHIN','$Project.ChIN',BASE_WORKDIR), &
                               FileEntry('MCLRDENS','$Project.MclrDens',BASE_WORKDIR,Purge=.true.), &
                               FileEntry('QDAT','$Project.Qdat',BASE_WORKDIR,Multi=MULTI_APPEND), &
                               FileEntry('MOTRA','$Project.tramo',BASE_WORKDIR,Multi=MULTI_APPEND), &
                               Grp_Orbitals, &
                               FileEntry('LUHLF','purge.tmp00',BASE_WORKDIR,Multi=MULTI_APPEND,Purge=.true.), &
                               Grp_MoldenFiles,Grp_FreqFiles,Grp_EspfFiles,Grp_RysFiles, &
                               FileEntry('ROT_HAM','H0_Rotate.txt',BASE_WORKDIR,Writable=.false.), &
                               FileEntry('ROT_VEC','Do_Rotate.txt',BASE_WORKDIR,Writable=.false.), &
                               FileEntry('LUPT2','PT2_Lag',BASE_WORKDIR), &
                               FileEntry('CASPTINP','$Project.Caspt2.Input',BASE_WORKDIR)]

end module Mclr_File_Map
