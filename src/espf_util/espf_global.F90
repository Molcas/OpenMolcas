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
use Constants, only: Zero

implicit none
private

integer(kind=iwp) :: nLebPt = 110
integer(kind=iwp), parameter :: MxExtPotComp = 10

! Total molecular charge enforcement (charge-conserving ESPF operator,
! Huix-Rotllant & Ferre, J. Chem. Theory Comput. 17, 538 (2021), section II.C):
! DoQCon = .true. when the QCON keyword is active
! PhiAv  = average external potential on the QM atoms, PhiAv = sum_A phi_A / N_QM
!          (set by InitB, zero when DoQCon is off)

logical(kind=iwp) :: DoQCon = .false.
real(kind=wp) :: PhiAv = Zero

public :: MxExtPotComp, nLebPt, DoQCon, PhiAv

end module espf_global
