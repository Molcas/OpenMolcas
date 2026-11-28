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
! Copyright (C) 2007, Bingbing Suo                                     *
!***********************************************************************

subroutine gdv_sequence_extspace_pt(ilw,irw)  !log_prod=

use gugaci_global, only: ilsegdownwei, value_lpext, vcm, vector2
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: ilw, irw
integer(kind=iwp) :: iij, mm, nn
real(kind=wp) :: wl

mm = ilw
nn = irw+1
do iij=1,ilsegdownwei
  mm = mm+1
  wl = value_lpext(iij)
  vector2(mm) = vector2(mm)+vcm(nn)*wl
  !if ((jpad == 1) .and. (ipae == 2)) then
  !  write(u6,'(a,4i6,3f18.8)') 'dv_test_pt 1 ',jpadl,ipael,mm,nn,wl,vcm(nn),vector2(mm)
  !end if
  !if ((jpadl == 1) .and. (ipael == 2)) then
  !  write(u6,'(a,4i6,3f18.8)') 'dv_test_pt 2 ',jpad,ipae,mm,nn,wl,vcm(nn),vector2(mm)
  !end if
end do

end subroutine gdv_sequence_extspace_pt
