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

! look for partial loops in active space drt and save them into disk

subroutine guga_ploop(npl,maxplcon)

use gugaci_global, only: idisk_array, idisk_lp, LuLoop, mhlpmax
use Definitions, only: iwp, u6

implicit none
integer(kind=iwp), intent(out) :: npl, maxplcon

maxplcon = 0
mhlpmax = 0
idisk_lp = 0
idisk_array(:) = 0
call idafile(luloop,1,idisk_array,13,idisk_lp)
npl = 0
call vd_lp_search(npl)
call dv_lp_search(npl)
call dd_lp_search(npl)
call dt_lp_search(npl)
call ds_lp_search(npl)
call tv_lp_search(npl)
call td_lp_search(npl)
call tt_lp_search(npl)
call ts_lp_search(npl)
call sv_lp_search(npl)
call sd_lp_search(npl)
call st_lp_search(npl)
call ss_lp_search(npl)

maxplcon = mhlpmax
idisk_lp = 0
call idafile(luloop,1,idisk_array,13,idisk_lp)
write(u6,'(4x,a,i20)') 'Max number of partial loops: ',mhlpmax
!write(u6,*) 'idisk_array'
!write(u6,'(13i8)') idisk_array

end subroutine guga_ploop
