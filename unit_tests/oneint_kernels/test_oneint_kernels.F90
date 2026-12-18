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

program test_oneint_kernels

use fruit, only: fruit_finalize, fruit_summary, get_failed_count, init_fruit, run_test_case
use test_oneint_kernels_mod, only: init_kernel_state, test_kinetic, test_kinetic_same_center, test_multipole, test_overlap, &
                                   test_overlap_same_center
use Definitions, only: iwp

implicit none
integer(kind=iwp) :: failed_count

call init_fruit()
call inimem()
call Init_LinAlg()
call init_kernel_state()

call run_test_case(test_overlap,'test_overlap')
call run_test_case(test_overlap_same_center,'test_overlap_same_center')
call run_test_case(test_multipole,'test_multipole')
call run_test_case(test_kinetic,'test_kinetic')
call run_test_case(test_kinetic_same_center,'test_kinetic_same_center')

call Free_HerRW()

call fruit_summary()
call fruit_finalize()
call get_failed_count(failed_count)

if (failed_count /= 0) error stop

end program test_oneint_kernels
