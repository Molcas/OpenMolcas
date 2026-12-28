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

program test_rs_rfo

use fruit, only: fruit_finalize, fruit_summary, get_failed_count, init_fruit, run_test_case
use test_rs_rfo_mod, only: test_iroot_fail, test_long_step_fail, test_normal_step
use Prgm, only: PrgmFree
use Definitions, only: iwp

implicit none
integer(kind=iwp) :: failed_count

call init_fruit()
call inimem()
call Init_LinAlg()

call run_test_case(test_long_step_fail,'test_long_step_fail')
call run_test_case(test_iroot_fail,'test_iroot_fail')
call run_test_case(test_normal_step,'test_normal_step')

call PrgmFree()

call fruit_summary()
call fruit_finalize()
call get_failed_count(failed_count)

if (failed_count /= 0) error stop

end program test_rs_rfo
