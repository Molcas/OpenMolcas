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

subroutine inn_ext_tt_drl_loop_unpack(iplplweiin,iplprweiin,n1415)
!***********************************************************************
! 26 feb 2007 - revised

use gugaci_global, only: idownwei_g131415, indx, logic_g1415, logic_g34a, logic_g34b, logic_g35a, logic_g35b, logic_g36a, &
                         logic_g36b, lpend34a, lpend34b, lpend35a, lpend35b, lpend36a, lpend36b, lpext_wei, lpsta34a, lpsta34b, &
                         lpsta35a, lpsta35b, lpsta36a, lpsta36b, mcroot, value_lpext, vector1, vector2
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: iplplweiin, iplprweiin, n1415
integer(kind=iwp) :: i, icle, ii, ii0, iii, iij, ilwtmp, iplplwei, iplprwei, irot, irtidx, irwtmp, lpend34, lpend35, lpend36, &
                     lpsta34, lpsta35, lpsta36, mm, mm0, nn, nn0
real(kind=wp) :: valuelp, valuelptmp1, valuetmp
logical(kind=iwp) :: logic_g14150, logic_g34b0, logic_g35b0, logic_g36b0

!write(u6,*) '  tt_test 2/2'

logic_g14150 = logic_g1415
logic_g36b0 = logic_g36b
logic_g35b0 = logic_g35b
logic_g34b0 = logic_g34b
if (iplplweiin == iplprweiin) then
  logic_g14150 = .false.
  logic_g36b0 = .false.
  logic_g35b0 = .false.
  logic_g34b0 = .false.
end if

do irot=1,mcroot
  irtidx = indx(irot)
  iplplwei = iplplweiin+irtidx
  iplprwei = iplprweiin+irtidx

  ii = 1
  if (logic_g14150) then
    mm = iplplwei
    nn = iplprwei
    do i=1,idownwei_g131415
      valuelp = value_lpext(ii)
      mm = mm+1
      nn = nn+1
      vector2(mm) = vector2(mm)+vector1(nn)*valuelp
      vector2(nn) = vector2(nn)+vector1(mm)*valuelp
      ii = ii+1
    end do
  end if

  ii0 = n1415         !severe_error

  do icle=1,2
    if (((icle == 1) .and. logic_g36a) .or. ((icle == 2) .and. logic_g36b0)) then
      if (icle == 1) then
        mm0 = iplplwei
        nn0 = iplprwei
        lpsta36 = lpsta36a
        lpend36 = lpend36a
      else
        mm0 = iplprwei
        nn0 = iplplwei
        lpsta36 = lpsta36b
        lpend36 = lpend36b
      end if
      do iii=lpsta36,lpend36,4
        ilwtmp = lpext_wei(iii)
        irwtmp = lpext_wei(iii+1)
        ii = ii0+lpext_wei(iii+2)
        mm = mm0+ilwtmp
        nn = nn0+irwtmp
        do i=1,lpext_wei(iii+3)
          valuelp = value_lpext(ii)
          vector2(mm) = vector2(mm)+vector1(nn)*valuelp
          vector2(nn) = vector2(nn)+vector1(mm)*valuelp
          mm = mm+1
          nn = nn+1
        end do
      end do
    end if

    if (((icle == 1) .and. logic_g35a) .or. ((icle == 2) .and. logic_g35b0)) then
      if (icle == 1) then
        mm0 = iplplwei
        nn0 = iplprwei
        lpsta35 = lpsta35a
        lpend35 = lpend35a
      else
        mm0 = iplprwei
        nn0 = iplplwei
        lpsta35 = lpsta35b
        lpend35 = lpend35b
      end if
      do iii=lpsta35,lpend35,4
        mm = mm0+lpext_wei(iii)
        nn = nn0+lpext_wei(iii+1)
        iij = ii0+lpext_wei(iii+2)
        valuelp = vector2(nn)
        valuelptmp1 = vector1(nn)
        do i=1,lpext_wei(iii+3)
          valuetmp = -value_lpext(iij)
          vector2(mm) = vector2(mm)+valuelptmp1*valuetmp
          valuelp = valuelp+vector1(mm)*valuetmp
          iij = iij+1
          mm = mm+1
        end do
        vector2(nn) = valuelp      !severe_error_1202
      end do
    end if

    if (((icle == 1) .and. logic_g34a) .or. ((icle == 2) .and. logic_g34b0)) then
      if (icle == 1) then
        mm0 = iplplwei
        nn0 = iplprwei
        lpsta34 = lpsta34a
        lpend34 = lpend34a
      else
        mm0 = iplprwei
        nn0 = iplplwei
        lpsta34 = lpsta34b
        lpend34 = lpend34b
      end if
      do iii=lpsta34,lpend34,4
        ilwtmp = lpext_wei(iii)
        irwtmp = lpext_wei(iii+1)
        mm = mm0+ilwtmp
        nn = nn0+irwtmp
        iij = ii0+lpext_wei(iii+2)
        valuelp = vector2(nn)
        valuelptmp1 = vector1(nn)
        do i=1,lpext_wei(iii+3)
          vector2(mm) = vector2(mm)+valuelptmp1*value_lpext(iij)
          valuelp = valuelp+vector1(mm)*value_lpext(iij)
          iij = iij+1
          mm = mm+1
        end do
        vector2(nn) = valuelp
      end do
    end if
  end do
end do

end subroutine inn_ext_tt_drl_loop_unpack
