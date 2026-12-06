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
!               2021,2023, Ignacio Fdez. Galvan                        *
!               2026, Roland Lindh                                     *
!***********************************************************************

module test_sorting_mod
use fruit, only: assert_equals, assert_true
use sorting, only: algorithms, argsort, sort, tAlgorithm
use sorting_funcs, only: geq_i, geq_r, leq_i, leq_r
use isotopes, only: maxatomnum, ptab
use Constants, only: OneHalf, Quart
use definitions, only: wp, iwp

implicit none
private

public :: test_sort_ints, test_sort_isotopes, test_sort_master, test_sort_reals

! not using the ElementList from the isotopes module because
! it is protected and proper initialization would require
! access to the isotopes_data.txt file
! (putting it here and not in the subroutine because of the lex_alphabet_leq problem, see below)
type Element
  character(len=2) :: symbol
end type Element
type(Element), allocatable :: ElementList(:)

! test_sort_master: integer and real keys with many ties, and the index
! orders the master implementation (sort with the comparison function
! passed as an internal procedure, before the sorting template) gave for
! them, with both algorithms
integer(kind=iwp), parameter :: n_master = 50
integer(kind=iwp) :: key_i(n_master)
real(kind=wp) :: key_r(n_master)
integer(kind=iwp), parameter :: argsort_i_leq_merge(n_master) = [11,22,33,44,3,14,25,36,47,6,17,28,39,50,9,20,31, &
  42,1,12,23,34,45,4,15,26,37,48,7,18,29,40,10,21, &
  32,43,2,13,24,35,46,5,16,27,38,49,8,19,30,41]
integer(kind=iwp), parameter :: argsort_i_geq_merge(n_master) = [8,19,30,41,5,16,27,38,49,2,13,24,35,46,10,21,32, &
  43,7,18,29,40,4,15,26,37,48,1,12,23,34,45,9,20, &
  31,42,6,17,28,39,50,3,14,25,36,47,11,22,33,44]
integer(kind=iwp), parameter :: argsort_r_leq_merge(n_master) = [13,26,39,1,14,27,40,2,15,28,41,3,16,29,42,4,17, &
  30,43,5,18,31,44,6,19,32,45,7,20,33,46,8,21,34, &
  47,9,22,35,48,10,23,36,49,11,24,37,50,12,25,38]
integer(kind=iwp), parameter :: argsort_r_geq_merge(n_master) = [12,25,38,11,24,37,50,10,23,36,49,9,22,35,48,8,21, &
  34,47,7,20,33,46,6,19,32,45,5,18,31,44,4,17,30, &
  43,3,16,29,42,2,15,28,41,1,14,27,40,13,26,39]
integer(kind=iwp), parameter :: sort_key_leq_merge(n_master) = [11,22,33,44,3,14,25,36,47,6,17,28,39,50,9,20,31, &
  42,1,12,23,34,45,4,15,26,37,48,7,18,29,40,10,21, &
  32,43,2,13,24,35,46,5,16,27,38,49,8,19,30,41]
integer(kind=iwp), parameter :: sort_key_geq_merge(n_master) = [8,19,30,41,5,16,27,38,49,2,13,24,35,46,10,21,32, &
  43,7,18,29,40,4,15,26,37,48,1,12,23,34,45,9,20, &
  31,42,6,17,28,39,50,3,14,25,36,47,11,22,33,44]
integer(kind=iwp), parameter :: argsort_i_leq_quick(n_master) = [43,32,21,2,35,46,13,24,38,5,27,49,16,41,8,30,19, &
  42,1,23,12,34,45,15,48,26,37,4,18,40,29,7,10,47, &
  6,28,50,39,17,31,9,20,44,33,22,11,36,25,14,3]
integer(kind=iwp), parameter :: argsort_i_geq_quick(n_master) = [47,36,25,14,44,33,22,11,28,6,39,17,3,40,15,37,48, &
  26,4,45,1,12,23,34,42,20,9,31,50,7,18,19,41,30, &
  8,27,5,38,16,49,35,24,2,46,13,32,21,43,10,29]
integer(kind=iwp), parameter :: argsort_r_leq_quick(n_master) = [38,25,12,36,23,49,37,24,50,11,34,47,21,35,9,48,22, &
  10,44,5,31,19,45,6,32,20,7,46,33,8,28,15,2,41, &
  29,3,16,42,30,4,17,43,18,39,26,13,40,1,27,14]
integer(kind=iwp), parameter :: argsort_r_geq_quick(n_master) = [41,15,28,1,40,14,27,39,26,13,31,44,43,30,17,4,42, &
  29,16,3,2,48,21,47,8,34,20,46,7,33,45,19,6,32, &
  18,5,36,49,23,10,35,22,9,37,24,50,11,38,25,12]
integer(kind=iwp), parameter :: sort_key_leq_quick(n_master) = [43,32,21,2,35,46,13,24,38,5,27,49,16,41,8,30,19, &
  42,1,23,12,34,45,15,48,26,37,4,18,40,29,7,10,47, &
  6,28,50,39,17,31,9,20,44,33,22,11,36,25,14,3]
integer(kind=iwp), parameter :: sort_key_geq_quick(n_master) = [47,36,25,14,44,33,22,11,28,6,39,17,3,40,15,37,48, &
  26,4,45,1,12,23,34,42,20,9,31,50,7,18,19,41,30, &
  8,27,5,38,16,49,35,24,2,46,13,32,21,43,10,29]

contains

subroutine test_sort_ints()
  integer(kind=iwp), parameter :: n_test = 10
  integer(kind=iwp) :: idx(n_test), numbers(n_test)

  numbers(:) = [10,13,78,-1,2,5,4,0,0,-3]
  idx(:) = argsort(numbers,leq_i)

  call assert_true(all(numbers(idx(:size(numbers)-1)) <= numbers(idx(2:))))
  call assert_equals(idx,[10,4,8,9,5,7,6,1,2,3],n_test)

  call sort(numbers,leq_i)

  call assert_true(all(numbers(:size(numbers)-1) <= numbers(2:)))
  call assert_equals(numbers,[-3,-1,0,0,2,4,5,10,13,78],n_test)

end subroutine test_sort_ints

subroutine test_sort_reals()
  integer(kind=iwp), parameter :: n_test = 10
  integer(kind=iwp) :: idx(n_test)
  real(kind=wp) :: numbers(n_test)

  numbers(:) = [0.471_wp,0.117_wp,-0.357_wp,0.318_wp,-0.696_wp,-0.426_wp,0.854_wp,0.343_wp,0.697_wp,-0.570_wp]
  idx(:) = argsort(numbers,leq_r)

  call assert_true(all(numbers(idx(:size(numbers)-1)) <= numbers(idx(2:))))
  call assert_equals(idx,[5,10,6,3,2,4,8,1,9,7],n_test)

end subroutine test_sort_reals

subroutine test_sort_isotopes()
  integer(kind=iwp) :: i
  integer(kind=iwp), allocatable :: idx(:)

  allocate(ElementList(MaxAtomNum))
  do i=1,MaxAtomNum
    ElementList(i)%symbol = adjustl(PTab(i))
  end do

  allocate(idx(lbound(elementlist,1):ubound(elementlist,1)))

  idx(:) = [(i,i=lbound(idx,1),ubound(idx,1))]

  call sort(idx,lex_alphabet_leq)

  call assert_true(all(elementlist(idx(:10))%symbol &
                       == ['Ac','Ag','Al','Am','Ar','As','At','Au','B ','Ba']))

end subroutine test_sort_isotopes

! this should be internal to test_sort_isotopes,
! but the nvidia/pgi compiler chokes on it (segmentation fault)
pure function lex_alphabet_leq(i,j)
  logical(kind=iwp) :: lex_alphabet_leq
  integer(kind=iwp), intent(in) :: i, j
  lex_alphabet_leq = elementlist(i)%symbol <= elementlist(j)%symbol
end function lex_alphabet_leq

! argsort (integer and real keys, leq and geq) and sort of an index array by
! a key (module procedure comparing key_i), with mergesort and quicksort:
! the same index orders as the master implementation, also for equal keys
subroutine test_sort_master()
  integer(kind=iwp) :: idx(n_master), k
  type(tAlgorithm), parameter :: alg_merge = tAlgorithm(algorithms%mergesort), alg_quick = tAlgorithm(algorithms%quicksort)

  do k=1,n_master
    key_i(k) = mod(37*k,11)-5
    key_r(k) = real(mod(53*k,13),kind=wp)*Quart-OneHalf
  end do

  idx(:) = argsort(key_i,leq_i,alg_merge)
  call assert_equals(idx,argsort_i_leq_merge,n_master,'argsort, integer, leq, mergesort')
  idx(:) = argsort(key_i,geq_i,alg_merge)
  call assert_equals(idx,argsort_i_geq_merge,n_master,'argsort, integer, geq, mergesort')
  idx(:) = argsort(key_r,leq_r,alg_merge)
  call assert_equals(idx,argsort_r_leq_merge,n_master,'argsort, real, leq, mergesort')
  idx(:) = argsort(key_r,geq_r,alg_merge)
  call assert_equals(idx,argsort_r_geq_merge,n_master,'argsort, real, geq, mergesort')
  idx(:) = argsort(key_i,leq_i,alg_quick)
  call assert_equals(idx,argsort_i_leq_quick,n_master,'argsort, integer, leq, quicksort')
  idx(:) = argsort(key_i,geq_i,alg_quick)
  call assert_equals(idx,argsort_i_geq_quick,n_master,'argsort, integer, geq, quicksort')
  idx(:) = argsort(key_r,leq_r,alg_quick)
  call assert_equals(idx,argsort_r_leq_quick,n_master,'argsort, real, leq, quicksort')
  idx(:) = argsort(key_r,geq_r,alg_quick)
  call assert_equals(idx,argsort_r_geq_quick,n_master,'argsort, real, geq, quicksort')
  ! the default algorithm is mergesort
  idx(:) = argsort(key_i,leq_i)
  call assert_equals(idx,argsort_i_leq_merge,n_master,'argsort, integer, leq, default')

  idx(:) = [(k,k=1,n_master)]
  call sort(idx,key_leq,alg_merge)
  call assert_equals(idx,sort_key_leq_merge,n_master,'sort by key, leq, mergesort')
  idx(:) = [(k,k=1,n_master)]
  call sort(idx,key_geq,alg_merge)
  call assert_equals(idx,sort_key_geq_merge,n_master,'sort by key, geq, mergesort')
  idx(:) = [(k,k=1,n_master)]
  call sort(idx,key_leq,alg_quick)
  call assert_equals(idx,sort_key_leq_quick,n_master,'sort by key, leq, quicksort')
  idx(:) = [(k,k=1,n_master)]
  call sort(idx,key_geq,alg_quick)
  call assert_equals(idx,sort_key_geq_quick,n_master,'sort by key, geq, quicksort')

end subroutine test_sort_master

pure function key_leq(i,j)
  logical(kind=iwp) :: key_leq
  integer(kind=iwp), intent(in) :: i, j
  key_leq = key_i(i) <= key_i(j)
end function key_leq

pure function key_geq(i,j)
  logical(kind=iwp) :: key_geq
  integer(kind=iwp), intent(in) :: i, j
  key_geq = key_i(i) >= key_i(j)
end function key_geq

end module test_sorting_mod

program test_sorting
use fruit, only: fruit_finalize, fruit_summary, get_failed_count, init_fruit, run_test_case
use definitions, only: iwp

implicit none
integer(kind=iwp) :: failed_count, i, seed_size

call random_seed(size=seed_size)
call random_seed(put=[(i,i=1,seed_size)])
call init_fruit()
call init_linalg()
call inimem()

call test_driver()

call fruit_summary()
call fruit_finalize()
call get_failed_count(failed_count)

if (failed_count /= 0) error stop

contains

subroutine test_driver()
  use test_sorting_mod, only: test_sort_ints, test_sort_isotopes, test_sort_master, test_sort_reals
  call run_test_case(test_sort_ints,'test_sort_ints')
  call run_test_case(test_sort_reals,'test_sort_reals')
  call run_test_case(test_sort_isotopes,'test_sort_isotopes')
  call run_test_case(test_sort_master,'test_sort_master')
end subroutine test_driver
end program test_sorting
