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

module Dynamix_File_Map

use Prgm_File_Types, only: BASE_WORKDIR, FileEntry
use Prgm_File_Groups, only: Grp_EspfFiles, Grp_GradFiles, Grp_WfnFiles

implicit none
private
public :: DynamixFileEntries

! Only the attributes that differ from the defaults are given. The defaults
! (see Prgm_File_Types) are: Multi=MULTI_NONE, Readable=.true., Writable=.true.,
! Copy=.false., Move=.false., Purge=.false., FastDir=.false., Lustre=.false.
type(FileEntry), parameter :: DynamixFileEntries(12+size(Grp_EspfFiles)+size(Grp_GradFiles)+size(Grp_WfnFiles)) = &
                              [FileEntry('DYNAMINP','$Project.Dynamix.Input',BASE_WORKDIR), &
                               FileEntry('comqum.dat','$Project.comqum.dat',BASE_WORKDIR), &
                               FileEntry('velocity.xyz','$Project.velocity.xyz',BASE_WORKDIR), &
                               FileEntry('fixforce.dmx','$Project.fixforce.dmx',BASE_WORKDIR), &
                               FileEntry('fixenergy.out','$Project.fixenergy.out',BASE_WORKDIR), &
                               FileEntry('prmcrd2','$Project.prmcrd2',BASE_WORKDIR), &
                               FileEntry('md.xyz','$Project.md.xyz',BASE_WORKDIR,Copy=.true.), &
                               FileEntry('md.prmcrd','$Project.md.prmcrd',BASE_WORKDIR,Copy=.true.), &
                               FileEntry('vmd.mdcrd','$Project.vmd.mdcrd',BASE_WORKDIR,Copy=.true.), &
                               FileEntry('md.energies','$Project.md.energies',BASE_WORKDIR,Copy=.true.), &
                               FileEntry('MOL2GROM','$Project.mol2grom',BASE_WORKDIR), &
                               FileEntry('DYN','$Project.dyn.h5',BASE_WORKDIR,Copy=.true.), &
                               Grp_EspfFiles,Grp_GradFiles,Grp_WfnFiles]

end module Dynamix_File_Map
