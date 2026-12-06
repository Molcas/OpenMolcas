!***********************************************************************
! This file is part of OpenMolcas.                                     *
!                                                                      *
! OpenMolcas is free software; you can redistribute it and/or modify   *
! it under the terms of the GNU Lesser General Public License, v. 2.1. *
! OpenMolcas is distributed in the hope that it will be useful, but it *
! is provided "as is" and without any express or implied warranties.   *
! For more details see the full text of the license in the file        *
! LICENSE or in <http://www.gnu.org/licenses/>.                        *
!***********************************************************************

#include "la_constants.f90"
#include "la_xisnan.F90"

module LAPACK_MOD_F90

implicit none
private

public :: dlartg, dlassq, zlassq

contains

#define _F90_
#include "lapack.fh"

end module LAPACK_MOD_F90
