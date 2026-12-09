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

! Unit tests for the roots and weights of the Rys quadrature.
!
! The Rys quadrature with n roots u_i = t_i^2 and weights w_i is exact
! for the moments
!
!   sum_i w_i u_i^k = F_k(T) = int_0^1 t^(2k) exp(-T t^2) dt,  k = 0..2n-1
!
! This property defines the roots and weights. It is checked for the
! tabulated fits (vRysRW, n <= nMxRys) and for the recursion-based
! routine (RtsWgh), over a grid of T that covers the tables and the
! asymptotic region. The reference F_k(T) is computed from a series
! with positive terms only, independent of the code under test.

module test_rys_rw_mod

use fruit, only: assert_true
use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Zero, One, Two
use Definitions, only: wp, iwp, u6

implicit none
private

! Highest number of roots tested with RtsWgh
integer(kind=iwp), parameter :: nRysMax = 19
! Allowed relative error of the moments.
! TolV, vRysRW: the fits for many roots are less accurate, see the
!               accuracies in the rysrw data file (1e-16 for 1 root to
!               1e-12 for 9 roots). One entry per tabulated root count.
! TolR, RtsWgh: limited by the interpolation in the abdata tables, which
!               gives errors of a few 1e-12 for 0 < T < 100 already for
!               one root.
real(kind=wp), parameter :: TGrid(19) = [Zero,1.0e-6_wp,0.01_wp,0.3_wp,One,2.5_wp,5.0_wp,7.7_wp,10.0_wp,15.0_wp,22.0_wp,30.0_wp, &
                                         41.0_wp,47.0_wp,55.0_wp,62.0_wp,75.0_wp,99.0_wp,130.0_wp], TolR = 5.0e-11_wp, &
                            TolV(9) = [1.0e-14_wp,1.0e-14_wp,1.0e-14_wp,1.0e-14_wp,1.0e-12_wp,1.0e-12_wp,5.0e-12_wp,5.0e-12_wp, &
                                       5.0e-12_wp]

public :: init_rys_state, nRysMax, test_rtswgh, test_vrysrw

contains

!> Read the tables for the roots and weights. The data files are found
!> through the seward .prgm file, so $MOLCAS must point to a build or
!> installation directory.
subroutine init_rys_state()
  use Prgm, only: PrgmInitC
  use Sizes_of_Seward, only: S
  use Her_RW, only: nPrp

  call PrgmInitC('seward',6)
  ! SetUpR needs Hermite roots of order 2*nRysMax = 38 <= MaxHer = 4*iAngMx+4 = 40
  nPrp = 4
  S%iAngMx = 9
  call SetHer(0)
  call SetUpR(nRysMax)

end subroutine init_rys_state

!> Tabulated roots and weights, nRys = 1..nMxRys.
subroutine test_vrysrw()
  use vRys_RW, only: nMxRys
  integer(kind=iwp) :: nRys
  real(kind=wp), allocatable :: Root(:,:), Weight(:,:)

  ! there must be tables to test
  call assert_true(nMxRys >= 1)
  ! more tabulated roots than tolerances: TolV must be extended
  call assert_true(nMxRys <= size(TolV,kind=iwp))
  do nRys=1,min(nMxRys,size(TolV,kind=iwp))
    call mma_allocate(Root,nRys,size(TGrid,kind=iwp),label='Root')
    call mma_allocate(Weight,nRys,size(TGrid,kind=iwp),label='Weight')
    Root(:,:) = Zero
    ! la = 1 to get the roots also for nRys = 1
    call vRysRW(1,0,0,0,TGrid,Root,Weight,size(TGrid,kind=iwp),nRys,0)
    call check_moments('vRysRW',nRys,Root,Weight)
    call mma_deallocate(Root)
    call mma_deallocate(Weight)
  end do

end subroutine test_vrysrw

!> Roots and weights from the recursion coefficients, nRys = 1..nRysMax.
subroutine test_rtswgh()
  integer(kind=iwp) :: nRys
  real(kind=wp), allocatable :: Root(:,:), Weight(:,:)

  do nRys=1,nRysMax
    call mma_allocate(Root,nRys,size(TGrid,kind=iwp),label='Root')
    call mma_allocate(Weight,nRys,size(TGrid,kind=iwp),label='Weight')
    call RtsWgh(TGrid,size(TGrid,kind=iwp),Root,Weight,nRys,0)
    call check_moments('RtsWgh',nRys,Root,Weight)
    call mma_deallocate(Root)
    call mma_deallocate(Weight)
  end do

end subroutine test_rtswgh

subroutine check_moments(Routine,nRys,Root,Weight)
  character(len=*), intent(in) :: Routine
  integer(kind=iwp), intent(in) :: nRys
  real(kind=wp), intent(in) :: Root(nRys,size(TGrid,kind=iwp)), Weight(nRys,size(TGrid,kind=iwp))
  integer(kind=iwp) :: iT, k
  real(kind=wp) :: Err, ErrMax, Ref
  logical(kind=iwp) :: ok

  ErrMax = Zero
  ok = .true.
  do iT=1,size(TGrid,kind=iwp)
    ! roots in (0,1) and ascending, weights positive
    ok = ok .and. all(Root(:,iT) > Zero) .and. all(Root(:,iT) < One) .and. all(Weight(:,iT) > Zero)
    if (nRys > 1) ok = ok .and. all(Root(2:,iT) > Root(:nRys-1,iT))
    do k=0,2*nRys-1
      Ref = Boys(k,TGrid(iT))
      Err = abs(sum(Weight(:,iT)*Root(:,iT)**k)-Ref)/Ref
      ErrMax = max(ErrMax,Err)
    end do
  end do
  ok = ok .and. (ErrMax <= Tolerance(Routine,nRys))
  if (.not. ok) write(u6,'(2A,I3,2(A,ES10.3))') Routine,': nRys=',nRys,' max relative error=',ErrMax,' tolerance=', &
                                                Tolerance(Routine,nRys)
  call assert_true(ok)

end subroutine check_moments

function Tolerance(Routine,nRys)
  real(kind=wp) :: Tolerance
  character(len=*), intent(in) :: Routine
  integer(kind=iwp), intent(in) :: nRys
  if (Routine == 'vRysRW') then
    Tolerance = TolV(nRys)
  else
    Tolerance = TolR
  end if
end function Tolerance

!> F_k(T) = exp(-T) sum_{i>=0} (2T)^i / ((2k+1)(2k+3)...(2k+2i+1))
!> All terms are positive, so there is no cancellation.
function Boys(k,T)
  real(kind=wp) :: Boys
  integer(kind=iwp), intent(in) :: k
  real(kind=wp), intent(in) :: T
  integer(kind=iwp) :: i
  real(kind=wp) :: Term

  Term = One/real(2*k+1,kind=wp)
  Boys = Term
  i = 0
  do
    i = i+1
    Term = Term*Two*T/real(2*k+2*i+1,kind=wp)
    Boys = Boys+Term
    if ((Term < epsilon(One)*1.0e-2_wp*Boys) .and. (real(2*k+2*i+1,kind=wp) > Two*T)) exit
  end do
  Boys = exp(-T)*Boys

end function Boys

end module test_rys_rw_mod
