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

module espf_global

use Definitions, only: wp, iwp

implicit none
private

integer(kind=iwp) :: nLebPt = 110
integer(kind=iwp), parameter :: MxExtPotComp = 10

public :: MxExtPotComp, nLebPt

end module espf_global
