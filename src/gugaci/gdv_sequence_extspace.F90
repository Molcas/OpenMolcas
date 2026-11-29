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

! 26 feb 2007 -bsuo- revised by suo bing for multi-root calculation

subroutine gdv_sequence_extspace(ilw,irw)
!***********************************************************************
! 26 feb 2007 - revised

use gugaci_global, only: ilsegdownwei, indx, log_prod, mcroot, value_lpext, vector1, vector2
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: ilw, irw
integer(kind=iwp) :: iij, irot, irtidx, mm, nn
real(kind=wp) :: valuelp, valuelptmp1, vlptmp

!write(u6,*) '  dv_test ','  vd_test '

! mrpt2
if (log_prod == 3) then
  call gdv_sequence_extspace_pt(ilw,irw)
  return
end if

do irot=1,mcroot
  irtidx = indx(irot)
  mm = ilw+irtidx
  nn = irw+1+irtidx
  valuelp = vector2(nn)
  valuelptmp1 = vector1(nn)
  do iij=1,ilsegdownwei
    vlptmp = value_lpext(iij)
    mm = mm+1
    vector2(mm) = vector2(mm)+valuelptmp1*vlptmp
    valuelp = valuelp+vector1(mm)*vlptmp
    !if ((mm == 86) .and. (nn == 5)) then
    !  write(u6,*) 'dv_test 1 ',vlptmp,vector2(mm)
    !end if
    !if ((mm == 5) .and. (nn == 86)) then
    !  write(u6,*) 'dv_test 2 ',valuelp,vector2(nn)
    !end if
  end do
  vector2(nn) = valuelp
end do

end subroutine gdv_sequence_extspace
