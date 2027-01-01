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

! Unit tests for SO_Exp_Matrix (module SO_Dense of RASSCF), U = exp(Fac A)
! for an antisymmetric A, with rotations of any size:
! - zero: A = 0 gives the unit matrix;
! - large angle: the 2 x 2 rotation by 1/10, 1, 10, 20 and 40 radians, against
!   the cosine and sine. A Taylor series with 40 terms has an error of 3e-9 at
!   10 and of 5e3 at 20;
! - large matrix: n = 12, a dense A with |A| = 60: U is orthogonal, and
!   exp(A) = exp(A/2)^2.

module test_so_exp_mod

use fruit, only: assert_true
use SO_Dense, only: SO_Exp_Matrix
use BLAS_wrappers, only: dgemm_
use Constants, only: Zero, One, Ten, Half
use Definitions, only: wp, iwp

implicit none
private

real(kind=wp), parameter :: Thr = 1.0e-12_wp

public :: test_large_angle, test_large_matrix, test_zero

contains

subroutine test_zero()
  integer(kind=iwp), parameter :: n = 3
  integer(kind=iwp) :: i
  real(kind=wp) :: A(n,n), U(n,n)
  A(:,:) = Zero
  call SO_Exp_Matrix(n,A,One,U)
  do i=1,n
    U(i,i) = U(i,i)-One
  end do
  call assert_true(maxval(abs(U)) <= Thr,'exp(0) = 1')
end subroutine test_zero

subroutine test_large_angle()
  integer(kind=iwp), parameter :: n = 2
  integer(kind=iwp) :: i
  real(kind=wp) :: A(n,n), Dev, U(n,n)
  real(kind=wp), parameter :: Angles(5) = [0.1_wp,One,Ten,20.0_wp,40.0_wp]
  A(:,:) = Zero
  A(1,2) = One
  A(2,1) = -One
  do i=1,size(Angles,kind=iwp)
    call SO_Exp_Matrix(n,A,Angles(i),U)
    Dev = max(abs(U(1,1)-cos(Angles(i))),abs(U(2,2)-cos(Angles(i))),abs(U(1,2)-sin(Angles(i))),abs(U(2,1)+sin(Angles(i))))
    call assert_true(Dev <= Thr,'2 x 2 rotation')
  end do
end subroutine test_large_angle

subroutine test_large_matrix()
  integer(kind=iwp), parameter :: n = 12
  integer(kind=iwp) :: i, j
  real(kind=wp) :: A(n,n), Prod(n,n), U(n,n), Uh(n,n)
  real(kind=wp), parameter :: ANorm = 60.0_wp
  do j=1,n
    A(j,j) = Zero
    do i=1,j-1
      A(i,j) = sin(real(i+3*j,kind=wp))
      A(j,i) = -A(i,j)
    end do
  end do
  A(:,:) = ANorm/sqrt(sum(A(:,:)**2))*A(:,:)
  call SO_Exp_Matrix(n,A,One,U)
  call SO_Exp_Matrix(n,A,Half,Uh)
  call dgemm_('T','N',n,n,n,One,U,n,U,n,Zero,Prod,n)
  do i=1,n
    Prod(i,i) = Prod(i,i)-One
  end do
  call assert_true(maxval(abs(Prod)) <= Thr,'exp(A) is orthogonal')
  call dgemm_('N','N',n,n,n,One,Uh,n,Uh,n,Zero,Prod,n)
  call assert_true(maxval(abs(Prod-U)) <= Thr,'exp(A) = exp(A/2)^2')
end subroutine test_large_matrix

end module test_so_exp_mod
