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

! Tests of the decision of the RASSI guard against the loss of digits in the
! CI transformation (RASSI_Guard): the limits, the keyword NOGUard, a
! cancellation that is not measured, and the loss from a small diagonal
! element of the orbital transformation.
module test_rassi_guard_mod

use fruit, only: assert_equals, assert_true
use RASSI_Guard, only: AllLost, H_Scale, RASSI_Guard_Level, RASSI_Loss_T
use Constants, only: Zero, One, Half
use Definitions, only: wp, iwp

implicit none
private

public :: test_level, test_loss_t

contains

subroutine test_level()

  real(kind=wp), parameter :: Above = 1.01_wp, Below = 0.99_wp, StopLim = 1.0e8_wp, WarnLim = 1.0e6_wp

  ! the limits, for each of the two losses alone
  call check(One,Zero,0,0,'no loss')
  call check(Below*WarnLim,Zero,0,0,'Cancel below the warning')
  call check(Above*WarnLim,Zero,1,1,'Cancel above the warning')
  call check(Below*StopLim,Zero,1,1,'Cancel below the stop')
  call check(Above*StopLim,Zero,2,1,'Cancel above the stop')
  call check(One,Below*WarnLim,0,0,'LossT below the warning')
  call check(One,Above*WarnLim,1,1,'LossT above the warning')
  call check(One,Below*StopLim,1,1,'LossT below the stop')
  call check(One,Above*StopLim,2,1,'LossT above the stop')
  ! all digits lost
  call check(AllLost,Zero,2,1,'Cancel = 1/epsilon')
  call check(huge(One),Zero,2,1,'Cancel = huge')
  call check(One,AllLost,2,1,'LossT = 1/epsilon')
  ! Cancel not measured: LossT decides
  call check(-One,Zero,0,0,'not measured')
  call check(-One,Above*WarnLim,1,1,'not measured, LossT above the warning')
  call check(-One,Above*StopLim,2,1,'not measured, LossT above the stop')

end subroutine test_level

!> The level without and with NOGUard
subroutine check(Cancel,LossT,Level,Level_NoStop,Text)

  real(kind=wp), intent(in) :: Cancel, LossT
  integer(kind=iwp), intent(in) :: Level, Level_NoStop
  character(len=*), intent(in) :: Text

  call assert_equals(Level,RASSI_Guard_Level(Cancel,LossT,.false._iwp),Text)
  call assert_equals(Level_NoStop,RASSI_Guard_Level(Cancel,LossT,.true._iwp),Text//', NOGUard')

end subroutine check

subroutine test_loss_t()

  real(kind=wp), parameter :: Thr = 1.0e-12_wp

  call assert_equals(One,RASSI_Loss_T(One,One)*H_Scale,Thr,'t = 1')
  ! quadratic in t, linear in the CI vector
  call assert_equals(One,RASSI_Loss_T(Half,1.0e-3_wp)/(0.5e6_wp/H_Scale),Thr,'t = 1e-3')
  ! a charge-transfer case (test 185): the whole CI vector is as small as t
  call assert_equals(0_iwp,RASSI_Guard_Level(One,RASSI_Loss_T(1.0e-5_wp,1.0e-5_wp),.false._iwp),'small CI vector')
  ! t = 0: all digits are lost, unless the vector is zero
  call assert_equals(AllLost,RASSI_Loss_T(0.1_wp,Zero),'t = 0')
  call assert_true(RASSI_Loss_T(Zero,Zero) == Zero,'t = 0, zero CI vector')
  call assert_true(RASSI_Loss_T(Zero,One) == Zero,'zero CI vector')
  ! t**2 underflows
  call assert_equals(AllLost,RASSI_Loss_T(One,1.0e-200_wp),'t = 1e-200')

end subroutine test_loss_t

end module test_rassi_guard_mod
