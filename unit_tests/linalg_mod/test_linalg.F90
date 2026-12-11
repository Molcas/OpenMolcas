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
! Copyright (C) 2020, Oskar Weser                                      *
!***********************************************************************

module test_linalg_mod
use fruit, only: assert_true
use linalg_mod, only: canonicalize, Gram_Schmidt, operator(.isclose.), mult, sym_diagonalize, symmetric
use constants, only: Zero, One, Ten
use definitions, only: wp, iwp

implicit none
private
real(kind=wp), parameter :: tolerance = Ten**2*epsilon(One)

public :: test_diagonalization, test_mult_N_N, test_mult_N_T, test_mult_T_N, test_mult_T_T

contains

subroutine test_mult_N_N()
  real(kind=wp), target :: A(20,10), B(10,20), C(size(A,1),size(B,2))
  real(kind=wp) :: expected(size(C,1),size(C,2))
  real(kind=wp), pointer :: raw_A(:), raw_B(:), raw_C(:)

  call random_number(A)
  call random_number(B)

  expected(:,:) = matmul(A,B)

  call mult(A,B,C)
  call assert_true(all(C .isclose. expected))

  raw_A(1:size(A)) => A(:,:)
  raw_B(1:size(B)) => B(:,:)
  raw_C(1:size(C)) => C(:,:)

  call mult(raw_A,shape(A),raw_B,shape(B),raw_C)
  call assert_true(all(C .isclose. expected))
end subroutine test_mult_N_N

subroutine test_mult_T_N()
  real(kind=wp), target :: A(20,10), B(20,10), C(size(A,2),size(B,2))
  real(kind=wp) :: expected(size(C,1),size(C,2))
  real(kind=wp), pointer :: raw_A(:), raw_B(:), raw_C(:)

  call random_number(A)
  call random_number(B)

  expected(:,:) = matmul(transpose(A),B)

  call mult(A,B,C,transpA=.true.)
  call assert_true(all(C .isclose. expected))

  raw_A(1:size(A)) => A(:,:)
  raw_B(1:size(B)) => B(:,:)
  raw_C(1:size(C)) => C(:,:)

  call mult(raw_A,shape(A),raw_B,shape(B),raw_C,transpA=.true.)
  call assert_true(all(C .isclose. expected))
end subroutine test_mult_T_N

subroutine test_mult_N_T()
  real(kind=wp), target :: A(20,10), B(20,10), C(size(A,1),size(B,1))
  real(kind=wp) :: expected(size(C,1),size(C,2))
  real(kind=wp), pointer :: raw_A(:), raw_B(:), raw_C(:)

  call random_number(A)
  call random_number(B)

  expected(:,:) = matmul(A,transpose(B))

  call mult(A,B,C,transpB=.true.)
  call assert_true(all(C .isclose. expected))

  raw_A(1:size(A)) => A(:,:)
  raw_B(1:size(B)) => B(:,:)
  raw_C(1:size(C)) => C(:,:)

  call mult(raw_A,shape(A),raw_B,shape(B),raw_C,transpB=.true.)
  call assert_true(all(C .isclose. expected))
end subroutine test_mult_N_T

subroutine test_mult_T_T()
  real(kind=wp), target :: A(20,10), B(10,20), C(size(A,2),size(B,1))
  real(kind=wp) :: expected(size(C,1),size(C,2))
  real(kind=wp), pointer :: raw_A(:), raw_B(:), raw_C(:)

  call random_number(A)
  call random_number(B)

  expected(:,:) = matmul(transpose(A),transpose(B))

  call mult(A,B,C,transpA=.true.,transpB=.true.)
  call assert_true(all(C .isclose. expected))

  raw_A(1:size(A)) => A(:,:)
  raw_B(1:size(B)) => B(:,:)
  raw_C(1:size(C)) => C(:,:)

  call mult(raw_A,shape(A),raw_B,shape(B),raw_C,transpA=.true.,transpB=.true.)
  call assert_true(all(C .isclose. expected))
end subroutine test_mult_T_T

subroutine test_diagonalization()
  ! dimension of the Eigenspaces
  integer(kind=iwp), parameter :: dimension_E(4) = [5,5,1,5], test_size = 10
  integer(kind=iwp) :: i, i_test, j, offset
  real(kind=wp) :: lambdas(sum(dimension_E)), M(size(lambdas),size(lambdas)), ref(size(M,1),size(M,2)), &
                   test_V(size(M,1),size(M,2)), tmp(size(M,2)), U(size(M,1),size(M,2)), V(size(M,1),size(M,2))

  ! create_test_matrix
  offset = 1
  do i=1,size(dimension_E)
    lambdas(offset:offset+dimension_E(i)-1) = real(i,kind=wp)
    offset = offset+dimension_E(i)
  end do

  M(:,:) = Zero
  do i=1,size(M,1)
    M(i,i) = lambdas(i)
  end do

  call get_rand_orthogonal(U)
  M(:,:) = matmul(matmul(transpose(U),M),U)
  call assert_true(symmetric(M))

  call sym_diagonalize(M,V,lambdas)

  ! test in canonical basis

  call canonicalize(V,lambdas)

  do i_test=1,test_size
    call create_test_V(V,dimension_E,test_V)
    call canonicalize(test_V,lambdas)

    ! Test that the canonicalized Eigenvectors are indeed Eigenvectors.
    do j=1,size(lambdas)
      call mult(M,test_V(:,j),tmp)
      call assert_true(all(lambdas(j)*test_V(:,j) .isclose. tmp))
    end do

    ! Test that canonicalized eigenvectors are always the same
    ! even if there are degenerate Eigenspaces.
    call assert_true(all(test_V .isclose. V))
  end do

  ! test with Roland's constraints

  call assert_true(size(V,1) == size(V,2))

  ref(:,:) = Zero

  do i=1,size(V,2)
    ref(i,i) = One
    ref(mod(i,size(V,1))+1,i) = -One
  end do

  call canonicalize(V,lambdas,ref)

  do i_test=1,test_size
    call create_test_V(V,dimension_E,test_V)
    call canonicalize(test_V,lambdas,ref)

    ! Test that the canonicalized Eigenvectors are indeed Eigenvectors.
    do j=1,size(lambdas)
      call mult(M,test_V(:,j),tmp)
      call assert_true(all(lambdas(j)*test_V(:,j) .isclose. tmp))
    end do

    ! Test that canonicalized eigenvectors are always the same
    ! even if there are degenerate Eigenspaces.
    call assert_true(all(test_V .isclose. V))
  end do

end subroutine test_diagonalization

!>  @brief
!>    Create random rotations inside degenerate Eigenspaces
!>
!>  @author
!>    Oskar Weser
!>
!>  @param[in] V The eigenvectors. It is assumed, that Eigenvectors from the same Eigenspace
!>          are neighbouring.
!>  @param[in] dimension_E The dimension for each Eigenspace.
!>  @param[out] test_V The eigenvectors where degenerate Eigenspaces are randomly changed.
subroutine create_test_V(V,dimension_E,test_V)
  real(kind=wp), intent(in) :: V(:,:)
  integer(kind=iwp), intent(in) :: dimension_E(:)
  real(kind=wp), intent(out) :: test_V(:,:)
  integer(kind=iwp) :: i, j, k, offset
  real(kind=wp), allocatable :: U(:,:)

  offset = 1
  test_V(:,:) = Zero
  do i=1,size(dimension_E)
    allocate(U(dimension_E(i),dimension_E(i)))
    call get_rand_orthogonal(U)

    do j=1,dimension_E(i)
      do k=1,dimension_E(i)
        test_V(:,offset+j-1) = test_V(:,offset+j-1)+U(k,j)*V(:,offset+k-1)
      end do
    end do
    offset = offset+dimension_E(i)
    deallocate(U)
  end do
end subroutine create_test_V

subroutine get_rand_orthogonal(U)
  real(kind=wp), intent(out) :: U(:,:)
  integer(kind=iwp) :: n_new
  real(kind=wp) :: basis(size(U,1),size(U,2))
  logical(kind=iwp) :: linear_independent

  linear_independent = .false.
  do while (.not. linear_independent)
    call random_number(basis)
    call Gram_Schmidt(basis,size(basis,2),U,n_new)
    linear_independent = n_new == size(basis,2)
  end do
end subroutine get_rand_orthogonal
end module test_linalg_mod

program test_linalg
use fruit, only: fruit_finalize, fruit_summary, get_failed_count, init_fruit, run_test_case
use definitions, only: iwp

implicit none
integer(kind=iwp) :: failed_count, i, seed_size

call random_seed(size=seed_size)
call random_seed(put=[(i,i=1,seed_size)])
call init_fruit()
call init_linalg()
call inimem()

call test_linalg_driver()

call fruit_summary()
call fruit_finalize()
call get_failed_count(failed_count)

if (failed_count /= 0) error stop

contains

subroutine test_linalg_driver()
  use test_linalg_mod, only: test_diagonalization, test_mult_N_N, test_mult_N_T, test_mult_T_N, test_mult_T_T
  call run_test_case(test_mult_N_N,'test_mult_N_N')
  call run_test_case(test_mult_T_N,'test_mult_T_N')
  call run_test_case(test_mult_N_T,'test_mult_N_T')
  call run_test_case(test_mult_T_T,'test_mult_T_T')
  call run_test_case(test_diagonalization,'test_diagonalization')
end subroutine test_linalg_driver
end program test_linalg
