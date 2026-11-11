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

use Prgm_File_Types, only: FileEntry, BASE_WORKDIR, MULTI_NONE
use Prgm_File_Groups, only: Grp_EspfFiles, Grp_GradFiles, Grp_WfnFiles

implicit none
private
public :: DynamixFileEntries

type(FileEntry), parameter :: DynamixFileEntries(12+size(Grp_EspfFiles)+size(Grp_GradFiles)+size(Grp_WfnFiles)) = &
  [FileEntry('DYNAMINP','$Project.Dynamix.Input',BASE_WORKDIR,Multi=MULTI_NONE, &
             Readable=.true.,Writable=.true.,Save=.false.,Move=.false.,Purge=.false.,FastDir=.false.,Lustre=.false.), &
   FileEntry('comqum.dat','$Project.comqum.dat',BASE_WORKDIR,Multi=MULTI_NONE, &
             Readable=.true.,Writable=.true.,Save=.false.,Move=.false.,Purge=.false.,FastDir=.false.,Lustre=.false.), &
   FileEntry('velocity.xyz','$Project.velocity.xyz',BASE_WORKDIR,Multi=MULTI_NONE, &
             Readable=.true.,Writable=.true.,Save=.false.,Move=.false.,Purge=.false.,FastDir=.false.,Lustre=.false.), &
   FileEntry('fixforce.dmx','$Project.fixforce.dmx',BASE_WORKDIR,Multi=MULTI_NONE, &
             Readable=.true.,Writable=.true.,Save=.false.,Move=.false.,Purge=.false.,FastDir=.false.,Lustre=.false.), &
   FileEntry('fixenergy.out','$Project.fixenergy.out',BASE_WORKDIR,Multi=MULTI_NONE, &
             Readable=.true.,Writable=.true.,Save=.false.,Move=.false.,Purge=.false.,FastDir=.false.,Lustre=.false.), &
   FileEntry('prmcrd2','$Project.prmcrd2',BASE_WORKDIR,Multi=MULTI_NONE, &
             Readable=.true.,Writable=.true.,Save=.false.,Move=.false.,Purge=.false.,FastDir=.false.,Lustre=.false.), &
   FileEntry('md.xyz','$Project.md.xyz',BASE_WORKDIR,Multi=MULTI_NONE, &
             Readable=.true.,Writable=.true.,Save=.true.,Move=.false.,Purge=.false.,FastDir=.false.,Lustre=.false.), &
   FileEntry('md.prmcrd','$Project.md.prmcrd',BASE_WORKDIR,Multi=MULTI_NONE, &
             Readable=.true.,Writable=.true.,Save=.true.,Move=.false.,Purge=.false.,FastDir=.false.,Lustre=.false.), &
   FileEntry('vmd.mdcrd','$Project.vmd.mdcrd',BASE_WORKDIR,Multi=MULTI_NONE, &
             Readable=.true.,Writable=.true.,Save=.true.,Move=.false.,Purge=.false.,FastDir=.false.,Lustre=.false.), &
   FileEntry('md.energies','$Project.md.energies',BASE_WORKDIR,Multi=MULTI_NONE, &
             Readable=.true.,Writable=.true.,Save=.true.,Move=.false.,Purge=.false.,FastDir=.false.,Lustre=.false.), &
   FileEntry('MOL2GROM','$Project.mol2grom',BASE_WORKDIR,Multi=MULTI_NONE, &
             Readable=.true.,Writable=.true.,Save=.false.,Move=.false.,Purge=.false.,FastDir=.false.,Lustre=.false.), &
   FileEntry('DYN','$Project.dyn.h5',BASE_WORKDIR,Multi=MULTI_NONE, &
             Readable=.true.,Writable=.true.,Save=.true.,Move=.false.,Purge=.false.,FastDir=.false.,Lustre=.false.), &
   Grp_EspfFiles,Grp_GradFiles,Grp_WfnFiles]

end module Dynamix_File_Map
