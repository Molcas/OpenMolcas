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
! Copyright (C) 2026, Roland Lindh                                     *
!***********************************************************************

! The decision of the guard of RASSI against the loss of digits in the CI
! transformation to biorthonormal orbitals (RASSI_CI_Guard)
module RASSI_Guard

use Constants, only: Zero, One
use Definitions, only: wp, iwp

implicit none
private

! AllLost: the loss at which no digit is left.
! H_Scale: the error of a Hamiltonian matrix element, in units of
! epsilon(1.0)*Loss/au. A scale from one case (naphthalene, two JobIph
! files), not a bound.
! WarnLim, StopLim: the limits of the loss for the warning and the stop,
! an estimated error of H of 3e-8 and 3e-6 au.
real(kind=wp), parameter :: AllLost = One/epsilon(One), H_Scale = 135.0_wp, StopLim = 1.0e8_wp, WarnLim = 1.0e6_wp

public :: AllLost, H_Scale, RASSI_Guard_Level, RASSI_Loss_T

contains

!> The loss of digits from a small diagonal element of the orbital
!> transformation, in the units of Cancel of CI_Lib_Transform:
!> CIMax/(H_Scale*tMin**2), at most AllLost. CIMax: the largest element of
!> the transformed CI vector; tMin: the smallest |t_kk| of its active
!> orbitals. The rounding of the vector, epsilon(1.0)*CIMax, also enters the
!> elements that should be as small as t_kk**2, and H multiplies them by
!> integrals over orbitals as large as 1/t_kk: an error of about
!> epsilon(1.0)*CIMax/tMin**2. Too high if orbital k is almost empty in both
!> states.
function RASSI_Loss_T(CIMax,tMin) result(Loss)

  real(kind=wp) :: Loss
  real(kind=wp), intent(in) :: CIMax, tMin

  if (CIMax <= Zero) then
    Loss = Zero
  else if (CIMax < AllLost*H_Scale*tMin**2) then
    Loss = CIMax/(H_Scale*tMin**2)
  else
    Loss = AllLost
  end if

end function RASSI_Loss_T

!> 0: no message, 1: warning, 2: stop (with NoStop a warning), for the
!> larger of the two losses, Cancel (CI_Lib_Transform; < 0: not measured) and
!> LossT (RASSI_Loss_T).
function RASSI_Guard_Level(Cancel,LossT,NoStop) result(Level)

  integer(kind=iwp) :: Level
  real(kind=wp), intent(in) :: Cancel, LossT
  logical(kind=iwp), intent(in) :: NoStop
  real(kind=wp) :: Loss

  Loss = max(Cancel,LossT)
  if (Loss <= WarnLim) then
    Level = 0
  else if ((Loss <= StopLim) .or. NoStop) then
    Level = 1
  else
    Level = 2
  end if

end function RASSI_Guard_Level

end module RASSI_Guard
