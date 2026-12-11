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

module EtWas

use Definitions, only: wp, iwp

implicit none
private

integer(kind=iwp) :: mBas(0:7), mIrrep, nASh(0:7), nCMo, nCred, nDSO, nISh(0:7), nPSOP, nScr1, nScr2
real(kind=wp) :: CoulFac, ExFac

public :: CoulFac, ExFac, mBas, mIrrep, nASh, nCMo, nCred, nDSO, nISh, nPSOP, nScr1, nScr2

end module EtWas
