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

module Vibrot_globals

use Definitions, only: wp, iwp

implicit none
private

integer(kind=iwp), parameter :: nobs = 10, npin = 500, npoint = 5000, nRot_Max = 200
integer(kind=iwp) :: iadvib, iallrot, IfPrWf, iobs, iscale, ispc, J1A, J1B, J2A, J2B, lambda, n0, n02, nop, nvib1, nvib21, Vibwvs, &
                     Vibwvs1, Vibwvs2
integer(kind=iwp) :: iad12(nRot_Max), iad13(nRot_Max), iadrsp(nRot_Max), iplot(nobs), npobs(nobs)
real(kind=wp) :: dRo(nobs), EoutO(npoint+4,nobs), Obsin(npin,nobs), R0o(nobs), R1o(nobs), RinO(npin,nobs)
character(len=80) :: Titobs(nobs)
character(len=9) :: DistUnit, EnerUnit
character(len=2) :: Atom1, Atom2

public :: Atom1, Atom2, DistUnit, dRo, EnerUnit, EoutO, iad12, iad13, iadrsp, iadvib, iallrot, ifPrWf, iobs, iplot, iscale, ispc, &
          J1A, J1B, J2A, J2B, lambda, n0, n02, nop, npin, npobs, npoint, nRot_Max, nvib1, nvib21, Obsin, R0o, R1o, RinO, Titobs, &
          Vibwvs, Vibwvs1, Vibwvs2

end module Vibrot_globals
