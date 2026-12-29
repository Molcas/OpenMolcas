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

! Unit tests for the no-abort mode of RS_RFO (Kriging_mod: RFO_NoAbort,
! RFO_Failed). RS_RFO takes the shortest step among the NumVal =
! min(6,n)+1 lowest roots of the augmented Hessian; for a positive
! definite H every such step has |dq| <= 1, so the failures are made
! with an indefinite H:
! - long step: n = 8, H = diag(-7,...,-1,1), g_i = 1e-3 (i <= 7), g_8 = 0;
!   the 7 lowest roots lie next to the 7 negative eigenvalues and each
!   gives |dq| ~ 1e3 > Thr_Check (100) < StepMax: RS_RFO would abort;
! - no usable root: the same H with g = 0; the 7 lowest roots have a zero
!   last component;
! - normal step: positive definite H, no failure, the RFO step.
! In no-abort mode a failure returns dq = 0, UpMeth = 'RFAIL',
! Step_Trunc = 'F' and RFO_Failed = .true.

module test_rs_rfo_mod

use fruit, only: assert_equals, assert_true
use Kriging_mod, only: RFO_Failed, RFO_NoAbort
use Constants, only: Zero, One, Half
use Definitions, only: wp, iwp

implicit none
private

integer(kind=iwp), parameter :: n8 = 8
real(kind=wp), parameter :: Thr_RS = 1.0e-7_wp

public :: test_iroot_fail, test_long_step_fail, test_normal_step

contains

subroutine Indefinite_H(H)
  real(kind=wp), intent(out) :: H(n8,n8)
  integer(kind=iwp) :: i
  H(:,:) = Zero
  do i=1,n8-1
    H(i,i) = real(i-n8,kind=wp)
  end do
  H(n8,n8) = One
end subroutine Indefinite_H

subroutine Check_Failed(dq,UpMeth,Step_Trunc)
  real(kind=wp), intent(in) :: dq(:)
  character(len=6), intent(in) :: UpMeth
  character, intent(in) :: Step_Trunc
  call assert_true(RFO_Failed,'RFO_Failed set')
  call assert_true(all(dq == Zero),'zero step')
  call assert_equals(UpMeth,'RFAIL ','UpMeth')
  call assert_equals(Step_Trunc,'F','Step_Trunc')
end subroutine Check_Failed

subroutine test_long_step_fail()
  real(kind=wp) :: dq(n8), dqHdq, g(n8), H(n8,n8)
  character(len=6) :: UpMeth
  character :: Step_Trunc
  call Indefinite_H(H)
  g(:) = 1.0e-3_wp
  g(n8) = Zero
  dq(:) = One
  dqHdq = Zero
  RFO_NoAbort = .true.
  RFO_Failed = .false.
  call RS_RFO(H,g,n8,dq,UpMeth,dqHdq,1.0e4_wp,Step_Trunc,Thr_RS)
  RFO_NoAbort = .false.
  call Check_Failed(dq,UpMeth,Step_Trunc)
  RFO_Failed = .false.
end subroutine test_long_step_fail

subroutine test_iroot_fail()
  real(kind=wp) :: dq(n8), dqHdq, g(n8), H(n8,n8)
  character(len=6) :: UpMeth
  character :: Step_Trunc
  call Indefinite_H(H)
  g(:) = Zero
  dq(:) = One
  dqHdq = Zero
  RFO_NoAbort = .true.
  RFO_Failed = .false.
  call RS_RFO(H,g,n8,dq,UpMeth,dqHdq,1.0e4_wp,Step_Trunc,Thr_RS)
  RFO_NoAbort = .false.
  call Check_Failed(dq,UpMeth,Step_Trunc)
  RFO_Failed = .false.
end subroutine test_iroot_fail

subroutine test_normal_step()
  integer(kind=iwp), parameter :: n2 = 2
  real(kind=wp) :: dq(n2), dqHdq, g(n2), H(n2,n2)
  character(len=6) :: UpMeth
  character :: Step_Trunc
  H(:,:) = Zero
  H(1,1) = One
  H(2,2) = Half
  g(:) = [0.1_wp,0.2_wp]
  dq(:) = Zero
  dqHdq = Zero
  RFO_NoAbort = .true.
  RFO_Failed = .false.
  call RS_RFO(H,g,n2,dq,UpMeth,dqHdq,One,Step_Trunc,Thr_RS)
  RFO_NoAbort = .false.
  call assert_true(.not. RFO_Failed,'no failure')
  call assert_equals(UpMeth,'RS-RFO','UpMeth')
  call assert_true((sum(dq**2) > Zero) .and. (sum(dq**2) <= One),'0 < |dq| <= 1')
end subroutine test_normal_step

end module test_rs_rfo_mod
