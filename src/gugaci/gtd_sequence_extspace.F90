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

subroutine gtd_sequence_extspace(iplplweiin,iplprweiin)
!***********************************************************************
! 26 feb 2007 - revised

use gugaci_global, only: indx, iweista_g25, iweista_g28, logic_g25a, logic_g25b, logic_g28a, mcroot, nint_g25, nint_g28, nwei_g25, &
                         nwei_g28, value_lpext, vector1, vector2
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: iplplweiin, iplprweiin
integer(kind=iwp) :: i, ilpvalue, iplplwei, iplprwei, irot, irtidx, itmp, mm, nn, nn0
real(kind=wp) :: vlptmp, vlptmp1, vlptmp2

!write(u6,*) ' td_test _1/2',' dt_test '

do irot=1,mcroot
  irtidx = indx(irot)
  iplplwei = iplplweiin+irtidx
  iplprwei = iplprweiin+irtidx

  ilpvalue = 0
  if (logic_g25a) then
    mm = iplplwei+iweista_g25-1
    nn0 = iplprwei
    do itmp=1,nint_g25
      ilpvalue = ilpvalue+1
      vlptmp = value_lpext(ilpvalue)
      nn = nn0
      do i=1,nwei_g25
        mm = mm+1
        nn = nn+1
        vector2(mm) = vector2(mm)+vector1(nn)*vlptmp
        vector2(nn) = vector2(nn)+vector1(mm)*vlptmp
      end do
    end do
  else if (logic_g25b) then
    mm = iplplwei+iweista_g25-1
    nn0 = iplprwei
    ilpvalue = ilpvalue+1
    do itmp=2,nint_g25
      ilpvalue = ilpvalue+1
      vlptmp = value_lpext(ilpvalue)
      nn = nn0
      do i=1,itmp-1
        mm = mm+1
        nn = nn+1
        vector2(mm) = vector2(mm)+vector1(nn)*vlptmp
        vector2(nn) = vector2(nn)+vector1(mm)*vlptmp
      end do
    end do
    mm = iplplwei+iweista_g28-1
    nn = iplprwei
    nn = nn+1
    do itmp=2,nwei_g28
      nn = nn+1
      vlptmp = vector2(nn)
      vlptmp1 = vector1(nn)
      ilpvalue = 0
      do i=1,itmp-1
        ilpvalue = ilpvalue+1
        vlptmp2 = -value_lpext(ilpvalue)
        mm = mm+1
        vector2(mm) = vector2(mm)+vlptmp1*vlptmp2
        vlptmp = vlptmp+vector1(mm)*vlptmp2
      end do
      vector2(nn) = vlptmp
    end do
  else if (logic_g28a) then
    mm = iplplwei+iweista_g28-1
    nn0 = iplprwei
    do nn=nn0+1,nn0+nwei_g28
      vlptmp = vector2(nn)
      vlptmp1 = vector1(nn)
      ilpvalue = 0
      do i=1,nint_g28
        ilpvalue = ilpvalue+1
        vlptmp2 = -value_lpext(ilpvalue)
        mm = mm+1
        vector2(mm) = vector2(mm)+vlptmp1*vlptmp2
        vlptmp = vlptmp+vector1(mm)*vlptmp2
      end do
      vector2(nn) = vlptmp
    end do
  end if
end do

end subroutine gtd_sequence_extspace
