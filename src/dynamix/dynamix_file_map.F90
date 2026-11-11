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

use Prgm_File_Types, only: FileEntry, FE, BASE_WORKDIR
use Prgm_File_Groups, only: Grp_EspfFiles, Grp_GradFiles, Grp_WfnFiles

implicit none
private
public :: DynamixFileEntries

contains

function DynamixFileEntries() result(A)
  type(FileEntry), allocatable :: A(:)

      A = [FE('DYNAMINP','$Project.Dynamix.Input','rwi',BASE_WORKDIR), &
           FE('comqum.dat','$Project.comqum.dat','rw',BASE_WORKDIR), &
           FE('velocity.xyz','$Project.velocity.xyz','rw',BASE_WORKDIR), &
           FE('fixforce.dmx','$Project.fixforce.dmx','rw',BASE_WORKDIR), &
           FE('fixenergy.out','$Project.fixenergy.out','rw',BASE_WORKDIR), &
           FE('prmcrd2','$Project.prmcrd2','rw',BASE_WORKDIR), &
           FE('md.xyz','$Project.md.xyz','rws',BASE_WORKDIR), &
           FE('md.prmcrd','$Project.md.prmcrd','rws',BASE_WORKDIR), &
           FE('vmd.mdcrd','$Project.vmd.mdcrd','rws',BASE_WORKDIR), &
           FE('md.energies','$Project.md.energies','rws',BASE_WORKDIR), &
           FE('MOL2GROM','$Project.mol2grom','rw',BASE_WORKDIR), &
           FE('DYN','$Project.dyn.h5','rws',BASE_WORKDIR), &
           Grp_EspfFiles(),Grp_GradFiles(),Grp_WfnFiles()]
end function DynamixFileEntries

end module Dynamix_File_Map
