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

! Unit tests for the in-core pivoted Cholesky decomposition of a
! positive semi-definite matrix D: CD_InCore_1, CD_InCore_1p (pivot
! indices) and CD_InCore_1p_w (weighted pivots, here unit weights).
! The vectors V must reproduce D, max|D - V V^T| small, also when the
! updated diagonal of a row that is not pivoted cancels to exactly 0.0
! while its off-diagonal residual does not.

module test_cd_incore_mod

use fruit, only: assert_equals, assert_true
use BLAS_wrappers, only: dgemm_
use Constants, only: Zero, One, Two, Three, Four, Five, Nine
use Definitions, only: wp, iwp

implicit none
private

! Thresholds as used by CD_InCore (convergence, negative and failing diagonal)
real(kind=wp), parameter :: Thr = 1.0e-12_wp, ThrFail = -1.0e-8_wp, ThrNeg = -1.0e-13_wp

public :: test_cancel, test_low_rank, test_neg_row

contains

!> Decompose D with all three routines; returns the vectors, the number of vectors,
!> the return codes and the pivot indices of the _1p and _1p_w routines.
subroutine decompose(n,D,iRtn,Vec,NumCho,irc,iD)
  integer(kind=iwp), intent(in) :: n, iRtn
  real(kind=wp), intent(in) :: D(n,n)
  real(kind=wp), intent(out) :: Vec(n,n)
  integer(kind=iwp), intent(out) :: NumCho, irc, iD(n)
  real(kind=wp) :: Wg(n), X(n,n)

  X(:,:) = D(:,:)
  Vec(:,:) = Zero
  iD(:) = 0
  Wg(:) = One
  select case (iRtn)
    case (1)
      call CD_InCore_1(X,n,Vec,n,NumCho,Thr,ThrNeg,ThrFail,irc)
    case (2)
      call CD_InCore_1p(X,n,Vec,n,NumCho,Thr,ThrNeg,ThrFail,iD,irc)
    case default
      call CD_InCore_1p_w(X,n,Wg,Vec,n,NumCho,Thr,ThrNeg,ThrFail,iD,irc)
  end select

end subroutine decompose

!> Largest element of |D - V V^T| (off-diagonal, diagonal) over the given rows/columns.
subroutine residual(n,D,Vec,NumCho,m,ErrOff,ErrDiag)
  integer(kind=iwp), intent(in) :: n, NumCho, m
  real(kind=wp), intent(in) :: D(n,n), Vec(n,n)
  real(kind=wp), intent(out) :: ErrOff, ErrDiag
  integer(kind=iwp) :: i, j
  real(kind=wp) :: R

  ErrOff = Zero
  ErrDiag = Zero
  do j=1,m
    do i=1,m
      R = abs(D(i,j)-sum(Vec(i,1:NumCho)*Vec(j,1:NumCho)))
      if (i == j) then
        ErrDiag = max(ErrDiag,R)
      else
        ErrOff = max(ErrOff,R)
      end if
    end do
  end do

end subroutine residual

!> After the first pivot (row 1) the updated diagonal of row 2 is 1-1 = 0.0
!> exactly, while its residual with row 3 is Dlt. The residual [[0,Dlt],[Dlt,1]] is
!> indefinite by Dlt^2 = 1e-20, far above ThrNeg, so no row is removed. Row 2
!> must keep Dlt in the second vector (pivot row 3); dropping it leaves an error
!> Dlt = 1e-10 in D(2,3).
subroutine test_cancel()
  integer(kind=iwp), parameter :: n = 3
  real(kind=wp), parameter :: Dlt = 1.0e-10_wp
  integer(kind=iwp) :: iD(n), irc, iRtn, NumCho
  real(kind=wp) :: D(n,n), ErrDiag, ErrOff, Vec(n,n)

  D(:,1) = [Four,Two,Two]
  D(:,2) = [Two,One,One+Dlt]
  D(:,3) = [Two,One+Dlt,Two]
  do iRtn=1,3
    call decompose(n,D,iRtn,Vec,NumCho,irc,iD)
    call assert_equals(0,irc)
    call assert_equals(2,NumCho)
    if (iRtn > 1) then
      call assert_equals(1,iD(1))
      call assert_equals(3,iD(2))
    end if
    call residual(n,D,Vec,NumCho,n,ErrOff,ErrDiag)
    call assert_true(ErrOff <= 1.0e-14_wp)
    call assert_true(ErrDiag <= abs(ThrNeg))
  end do

end subroutine test_cancel

!> Rank-5 matrix D = L L^T of dimension 20 (deterministic L): five vectors
!> reproduce D to rounding.
subroutine test_low_rank()
  integer(kind=iwp), parameter :: n = 20, nRank = 5
  integer(kind=iwp) :: i, iD(n), irc, iRtn, k, NumCho
  real(kind=wp) :: D(n,n), ErrDiag, ErrOff, L(n,nRank), Vec(n,n)

  do k=1,nRank
    do i=1,n
      L(i,k) = cos(0.37_wp*real(i*k,kind=wp)+0.1_wp*real(k,kind=wp))
    end do
  end do
  call dgemm_('N','T',n,n,nRank,One,L,n,L,n,Zero,D,n)
  do iRtn=1,3
    call decompose(n,D,iRtn,Vec,NumCho,irc,iD)
    call assert_equals(0,irc)
    call assert_equals(nRank,NumCho)
    call residual(n,D,Vec,NumCho,n,ErrOff,ErrDiag)
    call assert_true(max(ErrOff,ErrDiag) <= 1.0e-13_wp)
  end do

end subroutine test_low_rank

!> Row 3 gets the diagonal (1-1e-10)-1 < ThrNeg after the first pivot and is
!> removed. It must not enter the second vector (pivot row 2), although the
!> updated column 2 holds -1 in row 3; rows 1 and 2 stay exact.
subroutine test_neg_row()
  integer(kind=iwp), parameter :: n = 3
  integer(kind=iwp) :: iD(n), irc, iRtn, NumCho
  real(kind=wp) :: D(n,n), ErrDiag, ErrOff, Vec(n,n)

  D(:,1) = [Nine,Three,Three]
  D(:,2) = [Three,Five,One]
  D(:,3) = [Three,One,One-1.0e-10_wp]
  do iRtn=1,3
    call decompose(n,D,iRtn,Vec,NumCho,irc,iD)
    call assert_equals(0,irc)
    call assert_equals(2,NumCho)
    call assert_true(Vec(3,2) == Zero)
    call residual(n,D,Vec,NumCho,2,ErrOff,ErrDiag)
    call assert_true(max(ErrOff,ErrDiag) <= 1.0e-14_wp)
  end do

end subroutine test_neg_row

end module test_cd_incore_mod
