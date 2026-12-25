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

module Last_Energy_File_Map

use Prgm_File_Types, only: BASE_WORKDIR, FileEntry, MULTI_APPEND
use Prgm_File_Groups, only: Grp_AOInts, Grp_ChoInts, Grp_ChoTmpFiles, Grp_DkhFiles, Grp_EspfFiles, Grp_MoldenFiles, Grp_Orbitals, &
                            Grp_RasscfFiles, Grp_RysFiles, Grp_ScfFiles, Grp_SewInts

implicit none
private
public :: LastEnergyFileEntries

! Only the attributes that differ from the defaults are given. The defaults
! (see Prgm_File_Types) are: Multi=MULTI_NONE, Readable=.true., Writable=.true.,
! Copy=.false., Move=.false., Purge=.false., FastDir=.false., Lustre=.false.
type(FileEntry), parameter :: LastEnergyFileEntries(24+size(Grp_AOInts)+size(Grp_ChoInts)+size(Grp_ChoTmpFiles) &
                                                    +size(Grp_SewInts)+size(Grp_RysFiles)+size(Grp_ScfFiles) &
                                                    +size(Grp_MoldenFiles)+size(Grp_Orbitals)+size(Grp_RasscfFiles) &
                                                    +size(Grp_EspfFiles)+size(Grp_DkhFiles)) = &
                              [FileEntry('LAST_INP','$Project.Last_energy.Input',BASE_WORKDIR), &
                               FileEntry('SEWARINP','$Project.Seward.Input',BASE_WORKDIR), &
                               FileEntry('SCFINP','$Project.Scf.Input',BASE_WORKDIR), &
                               FileEntry('RASSCINP','$Project.Rasscf.Input',BASE_WORKDIR), &
                               FileEntry('DMRGSINP','$Project.Dmrgscf.Input',BASE_WORKDIR), &
                               FileEntry('MCPDFINP','$Project.Mcpdft.Input',BASE_WORKDIR), &
                               FileEntry('CASPTINP','$Project.Caspt2.Input',BASE_WORKDIR), &
                               FileEntry('MBPT2INP','$Project.Mbpt2.Input',BASE_WORKDIR), &
                               FileEntry('MOTRAINP','$Project.Motra.Input',BASE_WORKDIR), &
                               FileEntry('CCSDTINP','$Project.Ccsdt.Input',BASE_WORKDIR), &
                               FileEntry('ESPFINP','$Project.Espf.Input',BASE_WORKDIR), &
                               Grp_AOInts,Grp_ChoInts,Grp_ChoTmpFiles,Grp_SewInts,Grp_RysFiles,Grp_ScfFiles, &
                               Grp_MoldenFiles,Grp_Orbitals, &
                               FileEntry('JOBOLD','$Project$SubProject.JobOld',BASE_WORKDIR,Writable=.false.), &
                               FileEntry('JOBIPH','$Project$SubProject.JobIph',BASE_WORKDIR), &
                               FileEntry('VBWFN','$Project.VbWfn',BASE_WORKDIR), &
                               Grp_RasscfFiles, &
                               FileEntry('GV.off','$Project.GV.off',BASE_WORKDIR), &
                               FileEntry('GV1.off','$Project.GV1.off',BASE_WORKDIR), &
                               FileEntry('JOBMIX','$Project.JobMix',BASE_WORKDIR,Writable=.false.), &
                               FileEntry('LUCIEX','purge.tmp007',BASE_WORKDIR,Purge=.true.), &
                               FileEntry('MOLONE','purge.tmp009',BASE_WORKDIR,Purge=.true.), &
                               FileEntry('LUHLF','purge.tmp001',BASE_WORKDIR,Multi=MULTI_APPEND,Purge=.true.), &
                               FileEntry('MOLINT','purge.tmp004',BASE_WORKDIR,Multi=MULTI_APPEND,Purge=.true.), &
                               Grp_EspfFiles,Grp_DkhFiles, &
                               FileEntry('HLFGAM','$Project.HlfGam',BASE_WORKDIR), &
                               FileEntry('DEVNULL','purge.devnull',BASE_WORKDIR,Purge=.true.), &
                               FileEntry('DEVSTDOUT','stdout',BASE_WORKDIR)]

end module Last_Energy_File_Map
