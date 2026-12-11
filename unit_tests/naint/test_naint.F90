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

program test_naint

use fruit, only: fruit_finalize, fruit_summary, get_failed_count, init_fruit, run_test_case
use test_naint_mod, only: free_naint_state, init_naint_state, test_gaussian, test_mgaussian, test_nddo, test_notab, &
                          test_point_charge, test_point_charge_c2v, test_point_charge_same_center
use Definitions, only: iwp

implicit none
integer(kind=iwp) :: failed_count

call init_fruit()
call inimem()
call Init_LinAlg()
call init_naint_state()

call run_test_case(test_point_charge,'test_point_charge')
call run_test_case(test_point_charge_same_center,'test_point_charge_same_center')
call run_test_case(test_notab,'test_notab')
call run_test_case(test_nddo,'test_nddo')
call run_test_case(test_gaussian,'test_gaussian')
call run_test_case(test_mgaussian,'test_mgaussian')
call run_test_case(test_point_charge_c2v,'test_point_charge_c2v')

call free_naint_state()

call fruit_summary()
call fruit_finalize()
call get_failed_count(failed_count)

if (failed_count /= 0) error stop

end program test_naint
