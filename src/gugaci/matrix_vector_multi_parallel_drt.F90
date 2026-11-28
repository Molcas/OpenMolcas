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
! Copyright (C) 2007,2009, Bingbing Suo                                *
!***********************************************************************

subroutine matrix_vector_multi_parallel_drt(sechc)

use gugaci_global, only: log_prod, vint_ci
use Definitions, only: wp

implicit none
real(kind=wp), intent(out) :: sechc
real(kind=wp) :: sc1, sc2
real(kind=wp), external :: c_time

log_prod = 1
sc1 = c_time()

call readint(1,vint_ci)
call inner_space_loop()

call readint(2,vint_ci)
call sd_drt_ci_new()
call td_drt_ci_new()
call ds_drt_ci_new()
call dt_drt_ci_new()
call vd_drt_ci_new()
call dv_drt_ci_new()

call readint(3,vint_ci)
call dd_drt_ci_new()
call sv_drt_ci_new()
call tv_drt_ci_new()
call ss_drt_ci_new()
call st_drt_ci_new()
call tt_drt_ci_new()
call ts_drt_ci_new()

call readint(4,vint_ci)
call ext_space_loop()

sc2 = c_time()
sechc = sc2-sc1

end subroutine matrix_vector_multi_parallel_drt
