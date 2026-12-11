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

subroutine inn_ext_sv_loop_unpack(ilw,irw)   !,ilsegdownwei)
!***********************************************************************
! 26 feb 2007 - revised

use gugaci_global, only: ilsegdownwei, indx, log_prod, mcroot, value_lpext, vector1, vector2
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: ilw, irw
integer(kind=iwp) :: iij, irot, irtidx, mm, nn
real(kind=wp) :: valuelp, valuelptmp1

!write(u6,*) 'sv_test,   tv_test '
if (log_prod == 3) then
  call inn_ext_svloop_unpack_pt(ilw,irw)
  return
end if

do irot=1,mcroot
  irtidx = indx(irot)
  mm = ilw+irtidx
  nn = irw+1+irtidx
  valuelp = vector2(nn)
  valuelptmp1 = vector1(nn)
  do iij=1,ilsegdownwei
    mm = mm+1
    vector2(mm) = vector2(mm)+valuelptmp1*value_lpext(iij)
    valuelp = valuelp+vector1(mm)*value_lpext(iij)
  end do
  vector2(nn) = valuelp
end do

end subroutine inn_ext_sv_loop_unpack
