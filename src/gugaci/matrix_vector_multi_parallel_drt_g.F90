!***********************************************************************
! This file is part of OpenMolcas.                                     *
!                                                                      *
! OpenMolcas is free software; you can redistribute it and/or modify   *
! it under the terms of the GNU Lesser General Public License, v. 2.1. *
! OpenMolcas is distributed in the hope that it will be useful, but it *
! is provided "as is" and without any express or implied warranties.   *
! For more details see the full text of the license in the file        *
! LICENSE or in <http://www.gnu.org/licenses/>.                        *
!***********************************************************************

subroutine matrix_vector_multi_parallel_drt_g(sechc)

use Definitions, only: wp, u6

implicit none
real(kind=wp), intent(out) :: sechc
real(kind=wp) :: sc1, sc2
real(kind=wp), external :: c_time

write(u6,*)
sc1 = c_time()
call ext_space_loop_g()
call inner_space_loop_g()
call vd_drt_ci_new()
call dv_drt_ci_new()
call dd_drt_ci_new()
call dt_drt_ci_new()
call ds_drt_ci_new()
call tv_drt_ci_new()
call td_drt_ci_new()
call tt_drt_ci_new()
call ts_drt_ci_new()
call sv_drt_ci_new()
call sd_drt_ci_new_den()
call st_drt_ci_new()
call ss_drt_ci_new()
sc2 = c_time()
sechc = sc2-sc1
!write(u6,'(a42,2x,f10.2,2x,a1)') 'End of calculating density',' matrix, takes',sechc,'s'

end subroutine matrix_vector_multi_parallel_drt_g
