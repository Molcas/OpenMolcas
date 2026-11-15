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

module Rhodyn_File_Map

use Prgm_File_Types, only: FileEntry, BASE_WORKDIR

implicit none
private
public :: RhodynFileEntries

! Only the attributes that differ from the defaults are given. The defaults
! (see Prgm_File_Types) are: Multi=MULTI_NONE, Readable=.true., Writable=.true.,
! Copy=.false., Move=.false., Purge=.false., FastDir=.false., Lustre=.false.
type(FileEntry), parameter :: RhodynFileEntries(16) = &
                              [FileEntry('RASSD1','$Project.rassd1.h5',BASE_WORKDIR,Writable=.false.), &
                               FileEntry('RASSD2','$Project.rassd2.h5',BASE_WORKDIR,Writable=.false.), &
                               FileEntry('RASSD3','$Project.rassd3.h5',BASE_WORKDIR,Writable=.false.), &
                               FileEntry('RASSD4','$Project.rassd4.h5',BASE_WORKDIR,Writable=.false.), &
                               FileEntry('RASSD5','$Project.rassd5.h5',BASE_WORKDIR,Writable=.false.), &
                               FileEntry('RASSD6','$Project.rassd6.h5',BASE_WORKDIR,Writable=.false.), &
                               FileEntry('RASSISD','$Project.rassisd.h5',BASE_WORKDIR,Writable=.false.), &
                               FileEntry('HRFACT','$Project.hrfact.dat',BASE_WORKDIR,Writable=.false.), &
                               FileEntry('INDENS','$Project.indens.dat',BASE_WORKDIR,Writable=.false.), &
                               FileEntry('PULSE','$Project.pulse.dat',BASE_WORKDIR,Copy=.true.), &
                               FileEntry('SODENS','$Project.so_den.dat',BASE_WORKDIR,Copy=.true.), &
                               FileEntry('SFDENS','$Project.sf_den.dat',BASE_WORKDIR,Copy=.true.), &
                               FileEntry('CSFDEN','$Project.csf_den.dat',BASE_WORKDIR,Copy=.true.), &
                               FileEntry('DIPOLE','$Project.dipole.dat',BASE_WORKDIR,Copy=.true.), &
                               FileEntry('RDPREP','$Project.rdprep.h5',BASE_WORKDIR,Copy=.true.), &
                               FileEntry('RDOUT','$Project.rhodyn.h5',BASE_WORKDIR,Copy=.true.)]

end module Rhodyn_File_Map
