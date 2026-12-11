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

subroutine inn_ext_dd_loop_unpack(iplplweiin,iplprweiin)
!***********************************************************************
! 26 feb 2007 - revised

use gugaci_global, only: ildownwei_segdd, indx, int_dd_drl, irdownwei_segdd, logic_g49a, logic_g49b, logic_g50, mcroot, &
                         value_lpext, vector1, vector2
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: iplplweiin, iplprweiin
integer(kind=iwp) :: i, icle, ii, ildownwei, iplplwei, iplprwei, irdownwei, irot, irtidx, j, mm, mm0, nn
real(kind=wp) :: valuelp, valuelptmp1, valuetmp

! 'dd_test '

do irot=1,mcroot
  irtidx = indx(irot)
  iplplwei = iplplweiin+irtidx
  iplprwei = iplprweiin+irtidx

  ii = 1
  if (logic_g50) then         !arbl=.true.
    if (logic_g49b) then
      mm = iplplwei
      nn = iplprwei
      do i=1,ildownwei_segdd
        valuelp = value_lpext(ii)
        mm = mm+1
        nn = nn+1
        vector2(mm) = vector2(mm)+vector1(nn)*valuelp
        vector2(nn) = vector2(nn)+vector1(mm)*valuelp
        ii = ii+1
      end do
    end if

    ii = ii+int_dd_drl
    mm0 = iplplwei
    nn = iplprwei+1
    do icle=1,2
      do j=2,ildownwei_segdd
        nn = nn+1
        valuelp = vector2(nn)
        valuelptmp1 = vector1(nn)
        mm = mm0
        do i=1,j-1
          mm = mm+1
          valuetmp = value_lpext(ii)
          vector2(mm) = vector2(mm)+valuelptmp1*valuetmp
          valuelp = valuelp+vector1(mm)*valuetmp
          ii = ii+1
        end do
        vector2(nn) = valuelp
      end do
      if (.not. logic_g49b) exit
      mm0 = iplprwei
      nn = iplplwei+1
    end do

  else               !drl=.true.

    ii = ii+int_dd_drl
    if (logic_g49a) then
      mm0 = iplplwei
      nn = iplprwei
      ildownwei = ildownwei_segdd
      irdownwei = irdownwei_segdd
    else
      mm0 = iplprwei
      nn = iplplwei
      ildownwei = irdownwei_segdd
      irdownwei = ildownwei_segdd
    end if
    do j=1,irdownwei
      nn = nn+1
      valuelp = vector2(nn)
      valuelptmp1 = vector1(nn)
      mm = mm0
      do i=1,ildownwei
        mm = mm+1
        valuetmp = value_lpext(ii)
        vector2(mm) = vector2(mm)+valuelptmp1*valuetmp
        valuelp = valuelp+vector1(mm)*valuetmp
        ii = ii+1
      end do
      vector2(nn) = valuelp
    end do
  end if
end do

end subroutine inn_ext_dd_loop_unpack
