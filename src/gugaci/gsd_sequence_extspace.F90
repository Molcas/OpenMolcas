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

subroutine gsd_sequence_extspace(iplplweiin,iplprweiin)
!***********************************************************************
! 26 feb 2007 - revised

use gugaci_global, only: indx, ivaluesta_g26, iweista_g25, iweista_g26, iweista_g28, logic_g25a, logic_g25b, logic_g26, &
                         logic_g28a, mcroot, nint_g25, nint_g28, nwei_g25, nwei_g26, nwei_g28, v_sqtwo, value_lpext, vector1, &
                         vector2
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: iplplweiin, iplprweiin
integer(kind=iwp) :: i, ilpvalue, iplplwei, iplprwei, irot, irtidx, itmp, mm, nn, nn0
real(kind=wp) :: vlptmp, vlptmp1, vtmp

!write(u6,*) '  sd_test 1/2','  ds_test 011'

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
        vtmp = value_lpext(ilpvalue)
        mm = mm+1
        vector2(mm) = vector2(mm)+vlptmp1*vtmp
        vlptmp = vlptmp+vector1(mm)*vtmp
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
        mm = mm+1
        vector2(mm) = vector2(mm)+vlptmp1*value_lpext(ilpvalue)
        vlptmp = vlptmp+vector1(mm)*value_lpext(ilpvalue)
      end do
      vector2(nn) = vlptmp
    end do
  end if

  if (logic_g26) then
    ilpvalue = ivaluesta_g26
    mm = iplplwei+iweista_g26
    nn0 = iplprwei
    do nn=nn0+1,nn0+nwei_g26
      ilpvalue = ilpvalue+1
      vlptmp = value_lpext(ilpvalue)*v_sqtwo   !for g26
      vector2(mm) = vector2(mm)+vector1(nn)*vlptmp
      vector2(nn) = vector2(nn)+vector1(mm)*vlptmp
      mm = mm+1
    end do
  end if
end do

end subroutine gsd_sequence_extspace
