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
! Copyright (C) 2019, Oskar Weser                                      *
!               2026, Roland Lindh                                     *
!***********************************************************************

module sorting

use Definitions, only: wp, iwp

implicit none
private

public :: algorithms, argsort, bubble_sort_trsh, compare_int_t, sort, swap, tAlgorithm

! When to switch to naive sort, which scales with n^2,
! but requires less overhead.
integer(kind=iwp), parameter :: bubble_sort_trsh = 20

! TODO: Should be changed to default construction in the future.
! As of July 2019 the Sun and PGI compiler have problems.
type :: tAlgorithmValues
  integer(kind=iwp) :: mergesort, quicksort
end type
type(tAlgorithmValues), parameter :: algorithms = tAlgorithmValues(mergesort=1,quicksort=2)

type :: tAlgorithm
  integer(kind=iwp) :: val
end type
type(tAlgorithm), parameter :: default_algorithm = tAlgorithm(algorithms%mergesort)

! Should be an abstract interface
interface
  pure function compare_int_t(a,b)
    import :: iwp
    logical(kind=iwp) :: compare_int_t
    integer(kind=iwp), intent(in) :: a, b
  end function compare_int_t

  pure function compare_real_t(x,y)
    import :: wp, iwp
    logical(kind=iwp) :: compare_real_t
    real(kind=wp), intent(in) :: x, y
  end function compare_real_t
end interface

!> @brief
!>   Returns the indices that would sort a vector.
!>
!> @author Oskar Weser
!>
!> @details
!> The vector is sorted until f(v(i), v(i + 1)) is true for all i.
!> If you want to sort the vector increasingly, just use
!> \code{.unparsed}
!> pure function le(i, j)
!>   logical(kind=iwp) :: le
!>   integer(kind=iwp), intent(in) :: i, j
!>   le = i <= j
!> end function le
!> \endcode
!> The module `sorting_funcs` already contains many
!> widely used comparison functions.
!>
!> If you want to change the sorting algorithm, you can do so on the fly.
!> The default is always a stable sorting algorithm.
!> \code{.unparsed}
!>  call argsort(V, le, tAlgorithm(algorithms%mergesort))
!>  call argsort(V, le, tAlgorithm(algorithms%quicksort))
!> \endcode
!>
!> @param[in] V Integer or real vector to be sorted
!> @param[in] compare A logical pure function of two integer or real arguments.
!> @param[in] algorithm The sorting algorithm to use.
interface argsort
  module procedure :: I1D_argsort, R1D_argsort
end interface

interface swap
  module procedure :: i_swap, r_swap
end interface

contains

function I1D_argsort(V,compare,algorithm) result(idx)

  integer(kind=iwp), intent(in) :: V(:)
  procedure(compare_int_t) :: compare
  type(tAlgorithm), intent(in), optional :: algorithm
  integer(kind=iwp) :: i, idx(size(V))

  idx(:) = [(i,i=1,size(idx,kind=iwp))]

  select case (algorithm_val(algorithm))
    case (algorithms%mergesort)
      call mergesort_iV(idx,compare,V)
    case (algorithms%quicksort)
      call quicksort_iV(idx,compare,V)
  end select

end function I1D_argsort

function R1D_argsort(V,compare,algorithm) result(idx)

  real(kind=wp), intent(in) :: V(:)
  procedure(compare_real_t) :: compare
  type(tAlgorithm), intent(in), optional :: algorithm
  integer(kind=iwp) :: i, idx(size(V))

  idx(:) = [(i,i=1,size(idx,kind=iwp))]

  select case (algorithm_val(algorithm))
    case (algorithms%mergesort)
      call mergesort_rV(idx,compare,V)
    case (algorithms%quicksort)
      call quicksort_rV(idx,compare,V)
  end select

end function R1D_argsort

!> @brief
!>   Sort the array V in place.
!>
!> @author Oskar Weser
!>
!> @details
!> The array is sorted until f(v(i), v(i + 1)) is true for all i.
!> If you e.g. want to sort an array increasingly, just use
!> \code{.unparsed}
!> pure function le(i, j)
!>   logical(kind=iwp) :: le
!>   integer(kind=iwp), intent(in) :: i, j
!>   le = i <= j
!> end function le
!> \endcode
!> The module `sorting_funcs` already contains many
!> widely used comparison functions.
!>
!> The real power of this routine shines, when the array
!> is treated as an index array of other matrices or tensors.
!> If you want to sort a 2D-matrix according to the column sum,
!> just use:
!> \code{.unparsed}
!>  integer(kind=iwp) :: col_idx(lbound(matrix, 2):ubound(matrix, 2))
!>  col_idx = [(i, i = lbound(col_idx, 1), ubound(col_idx, 1))]
!>  call sort(col_idx, col_sum)
!> \endcode
!> with a module procedure (matrix being module data of its module)
!> \code{.unparsed}
!>   pure function col_sum(i, j)
!>     logical(kind=iwp) :: col_sum
!>     integer(kind=iwp), intent(in) :: i, j
!>     col_sum = sum(abs(matrix(:, i))) <= sum(abs(matrix(:, j)))
!>   end function col_sum
!> \endcode
!> Do not pass an internal procedure as compare: the compilers implement
!> that with a trampoline on the stack, which needs an executable stack
!> and fails under AddressSanitizer (use-after-return detection).
!> If you want to change the sorting algorithm, you can do so on the fly.
!> The default is always a stable sorting algorithm.
!> \code{.unparsed}
!>  call sort(col_idx, col_sum, tAlgorithm(algorithms%mergesort))
!>  call sort(col_idx, col_sum, tAlgorithm(algorithms%quicksort))
!> \endcode
!>
!> @param[in] V Integer 1D-Array to be sorted
!> @param[in] compare A logical pure function of two integer arguments.
!> @param[in] algorithm The sorting algorithm to use.
subroutine sort(V,compare,algorithm)

  integer(kind=iwp), intent(inout) :: V(:)
  procedure(compare_int_t) :: compare
  type(tAlgorithm), intent(in), optional :: algorithm

  select case (algorithm_val(algorithm))
    case (algorithms%mergesort)
      call mergesort(V,compare)
    case (algorithms%quicksort)
      call quicksort(V,compare)
  end select

end subroutine sort

!> The value of the optional algorithm (default_algorithm if absent)
function algorithm_val(algorithm) result(val)

  type(tAlgorithm), intent(in), optional :: algorithm
  integer(kind=iwp) :: val

  if (present(algorithm)) then
    val = algorithm%val
  else
    val = default_algorithm%val
  end if

end function algorithm_val

subroutine i_swap(a,b)

  integer(kind=iwp), intent(inout) :: a, b
  integer(kind=iwp) :: t

  t = a
  a = b
  b = t

end subroutine i_swap

subroutine r_swap(a,b)

  real(kind=wp), intent(inout) :: a, b
  real(kind=wp) :: t

  t = a
  a = b
  b = t

end subroutine r_swap

! The sorting engine (sorting_template.fh): for sort, comparing the elements
! of the array, and for argsort, comparing the elements of an integer or
! real key array V at the indices being sorted

#define _SUFFIX_
#define _CMP_TYPE_ compare_int_t
#define _K_
#define _KEY_ARG_
#define _KEY_DECL_
#include "sorting_template.fh"

#define _SUFFIX_ _iV
#define _CMP_TYPE_ compare_int_t
#define _K_ V
#define _KEY_ARG_ ,V
#define _KEY_DECL_ integer(kind=iwp), intent(in) :: V(:)
#include "sorting_template.fh"

#define _SUFFIX_ _rV
#define _CMP_TYPE_ compare_real_t
#define _K_ V
#define _KEY_ARG_ ,V
#define _KEY_DECL_ real(kind=wp), intent(in) :: V(:)
#include "sorting_template.fh"

end module sorting
