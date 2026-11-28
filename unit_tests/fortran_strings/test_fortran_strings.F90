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

#include "compiler_features.h"

module test_fortran_strings_mod
use fruit, only: assert_true
use fortran_strings, only: Destroy_StringWrapper_Array, split, str, StringWrapper_t
use filesystem, only: basename

implicit none
private

public :: test_split

contains

subroutine test_split()
  type(StringWrapper_t), allocatable :: splitted(:)
  character(len=*), parameter :: names = 'Schroedinger Born Oppenheimer', path = '/home/mustermann/file.txt'

  ! Bug in GFortran at least up to 10.01
  ! https://gcc.gnu.org/bugzilla/show_bug.cgi?id=96047
  ! If the problem persists in higher versions, adjust the following line.
# if (__GNUC__) && defined(_WARNING_WORKAROUND_)
  allocate(splitted(0))
# endif

  call split(path,'/',splitted)
  call assert_true(str(splitted(1)%str) == '')
  call assert_true(str(splitted(2)%str) == 'home')
  call assert_true(str(splitted(3)%str) == 'mustermann')
  call assert_true(str(splitted(4)%str) == 'file.txt')
  call Destroy_StringWrapper_Array(splitted)

  call split(names,' ',splitted)
  call assert_true(str(splitted(1)%str) == 'Schroedinger')
  call assert_true(str(splitted(2)%str) == 'Born')
  call assert_true(str(splitted(3)%str) == 'Oppenheimer')
  call Destroy_StringWrapper_Array(splitted)

  call assert_true('file.txt' == basename(path))
  call assert_true('files' == basename('/home/mustermann/files/'))
end subroutine test_split

end module test_fortran_strings_mod

program test_fortran_strings
use fruit, only: fruit_finalize, fruit_summary, get_failed_count, init_fruit, run_test_case
use definitions, only: iwp

implicit none
integer(kind=iwp) :: failed_count, i, seed_size

call random_seed(size=seed_size)
call random_seed(put=[(i,i=1,seed_size)])
call init_fruit()
call init_linalg()
call inimem()

call test_fortran_strings_driver()

call fruit_summary()
call fruit_finalize()
call get_failed_count(failed_count)

if (failed_count /= 0) error stop

contains

subroutine test_fortran_strings_driver()
  use test_fortran_strings_mod, only: test_split
  call run_test_case(test_split,'test_split')
end subroutine test_fortran_strings_driver
end program test_fortran_strings
