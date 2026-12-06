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

subroutine inn_ext_svloop_unpack_pt(ilw,irw)

use gugaci_global, only: ilsegdownwei, value_lpext, vcm, vector2
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: ilw, irw
integer(kind=iwp) :: iij, mm, nn
real(kind=wp) :: wl
!character(len=16) :: loop_type

!loop_type = ' sv_test_pt, tv_test_pt'
mm = ilw
nn = irw+1
do iij=1,ilsegdownwei
  mm = mm+1
  wl = value_lpext(iij)
  vector2(mm) = vector2(mm)+vcm(nn)*wl
  !vector2(mm) = vector2(mm)+vcm0(nn)*wl
  !if (mm == mtest)then
  !  write(nf2,'(2i5,3f18.10)') 1, nn,vcm0(nn),wl,vector2(mm-ndim_h0)
  !end if
end do

end subroutine inn_ext_svloop_unpack_pt
