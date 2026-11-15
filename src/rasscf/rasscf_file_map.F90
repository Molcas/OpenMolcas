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

module Rasscf_File_Map

use Prgm_File_Types, only: FileEntry, BASE_WORKDIR, MULTI_APPEND
use Prgm_File_Groups, only: Grp_AOInts, Grp_ChemPS2Files, Grp_ChoInts, Grp_EspfFiles, Grp_GeoData, Grp_MoldenFiles, &
                            Grp_Orbitals, Grp_RasscfFiles, Grp_RysFiles, Grp_WfnFiles

implicit none
private
public :: RasscfFileEntries

! Only the attributes that differ from the defaults are given. The defaults
! (see Prgm_File_Types) are: Multi=MULTI_NONE, Readable=.true., Writable=.true.,
! Copy=.false., Move=.false., Purge=.false., FastDir=.false., Lustre=.false.
type(FileEntry), parameter :: RasscfFileEntries(20+size(Grp_AOInts)+size(Grp_ChoInts)+size(Grp_RysFiles) &
                                                +size(Grp_RasscfFiles)+size(Grp_Orbitals)+size(Grp_WfnFiles) &
                                                +size(Grp_MoldenFiles)+size(Grp_ChemPS2Files)+size(Grp_EspfFiles) &
                                                +size(Grp_GeoData)) = &
                              [FileEntry('RASSCINP','$Project.Rasscf.Input',BASE_WORKDIR), &
                               Grp_AOInts,Grp_ChoInts, &
                               FileEntry('MPPROP','$Project.MpProp',BASE_WORKDIR), &
                               Grp_RysFiles, &
                               FileEntry('JOBOLD','$Project$SubProject.JobOld',BASE_WORKDIR,Writable=.false.), &
                               FileEntry('JOBIPH','$Project$SubProject.JobIph',BASE_WORKDIR), &
                               FileEntry('VBWFN','$Project.VbWfn',BASE_WORKDIR), &
                               Grp_RasscfFiles,Grp_Orbitals,Grp_WfnFiles, &
                               FileEntry('LPDFTDM','$Project.tdm_4_lpdft.h5',BASE_WORKDIR,Copy=.true.), &
                               FileEntry('NQGRID','$Project.NqGrid',BASE_WORKDIR), &
                               Grp_MoldenFiles, &
                               FileEntry('GV.off','$Project$SubProject.GV.off',BASE_WORKDIR), &
                               FileEntry('GV1.off','$Project$SubProject.GV1.off',BASE_WORKDIR), &
                               FileEntry('TRAONE','$Project.TraOne',BASE_WORKDIR,Multi=MULTI_APPEND,Copy=.true.), &
                               FileEntry('FCIDUMP','$Project.FciDmp',BASE_WORKDIR,Copy=.true.), &
                               FileEntry('H5FCIDUMP','$Project.FciDmp.h5',BASE_WORKDIR,Copy=.true.), &
                               FileEntry('FORT55','fort.55',BASE_WORKDIR,Copy=.true.), &
                               FileEntry('FCINP','$Project.FciInp',BASE_WORKDIR,Copy=.true.), &
                               Grp_ChemPS2Files,Grp_EspfFiles,Grp_GeoData, &
                               FileEntry('ROT_HAM','H0_Rotate.txt',BASE_WORKDIR), &
                               FileEntry('ROT_VEC','Do_Rotate.txt',BASE_WORKDIR,Writable=.false.), &
                               FileEntry('ROT_HAM0','H0_Rotate0.txt',BASE_WORKDIR,Writable=.false.), &
                               FileEntry('ROT_VEC0','Do_Rotate0.txt',BASE_WORKDIR,Writable=.false.), &
                               FileEntry('VECDET','$Project$SubProject.VecDet',BASE_WORKDIR,Multi=MULTI_APPEND,Copy=.true.), &
                               FileEntry('LUPT2GRD','PT2GRD',BASE_WORKDIR,Multi=MULTI_APPEND,Purge=.true.)]

end module Rasscf_File_Map
