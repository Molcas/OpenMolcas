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

use Prgm_File_Types, only: FileEntry, FE, BASE_WORKDIR

implicit none
private
public :: RhodynFileEntries

contains

function RhodynFileEntries() result(A)
  type(FileEntry), allocatable :: A(:)

  A = [FE('RASSD1','$Project.rassd1.h5','ro',BASE_WORKDIR), &
       FE('RASSD2','$Project.rassd2.h5','ro',BASE_WORKDIR), &
       FE('RASSD3','$Project.rassd3.h5','ro',BASE_WORKDIR), &
       FE('RASSD4','$Project.rassd4.h5','ro',BASE_WORKDIR), &
       FE('RASSD5','$Project.rassd5.h5','ro',BASE_WORKDIR), &
       FE('RASSD6','$Project.rassd6.h5','ro',BASE_WORKDIR), &
       FE('RASSISD','$Project.rassisd.h5','ro',BASE_WORKDIR), &
       FE('HRFACT','$Project.hrfact.dat','ro',BASE_WORKDIR), &
       FE('INDENS','$Project.indens.dat','ro',BASE_WORKDIR), &
       FE('PULSE','$Project.pulse.dat','rws',BASE_WORKDIR), &
       FE('SODENS','$Project.so_den.dat','rws',BASE_WORKDIR), &
       FE('SFDENS','$Project.sf_den.dat','rws',BASE_WORKDIR), &
       FE('CSFDEN','$Project.csf_den.dat','rws',BASE_WORKDIR), &
       FE('DIPOLE','$Project.dipole.dat','rws',BASE_WORKDIR), &
       FE('RDPREP','$Project.rdprep.h5','rws',BASE_WORKDIR), &
       FE('RDOUT','$Project.rhodyn.h5','rws',BASE_WORKDIR)]
end function RhodynFileEntries

end module Rhodyn_File_Map
