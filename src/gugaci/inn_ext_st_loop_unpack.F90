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

subroutine inn_ext_st_loop_unpack(iplplweiin,iplprweiin)
!***********************************************************************
! 26 feb 2007 - revised

use gugaci_global, only: ibsm_ext, idownwei_g131415, iesm_ext, indx, ism_g2g4, iwt_sm_s_ext, logic_g1415, logic_g2g4a, &
                         logic_g2g4b, logic_g34a, logic_g34b, logic_g35a, logic_g35b, logic_g36a, logic_g36b, lpend34a, lpend34b, &
                         lpend35a, lpend35b, lpend36a, lpend36b, lpext_wei, lpsta34a, lpsta34b, lpsta35a, lpsta35b, lpsta36a, &
                         lpsta36b, mcroot, ng_sm, nvalue_space_ss, value_lpext, vector1, vector2
use Symmetry_Info, only: Mul
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: iplplweiin, iplprweiin
integer(kind=iwp) :: i, ia, iaend, iasta, ib, ibend, ibsta, icle, ii, ii0, iii, iij, ilwtmp, iplplwei, iplprwei, irot, irtidx, &
                     irwtmp, isma, ismb, lpend34, lpend35, lpend36, lpsta34, lpsta35, lpsta36, mm, mm0, nn, nn0, nna, nnb
real(kind=wp) :: valtmp, valuelp, valuelp1, valuelp2, valuelptmp1, valuelptmp2, valuetmp

!write(u6,*) ' st_test 1/2'

do irot=1,mcroot
  irtidx = indx(irot)
  iplplwei = iplplweiin+irtidx
  iplprwei = iplprweiin+irtidx

  ii = 1
  if (logic_g1415) then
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

  !write(u6,*) 'st_g2g4a',iplplwei,iplprwei,vector2(137)
  ii0 = ii
  if (logic_g2g4a) then
    ii = ii0
    mm0 = iplplwei
    nn0 = iplprwei+iwt_sm_s_ext
    mm = mm0            !severe_error
    do ismb=1,ng_sm
      isma = Mul(ismb,ism_g2g4)
      if (isma > ismb) cycle
      ibsta = ibsm_ext(ismb)
      ibend = iesm_ext(ismb)
      iasta = ibsm_ext(isma)
      iaend = iesm_ext(isma)
      if (ismb == isma) ibsta = ibsta+1
      nna = nn0+ibsta-1
      do ib=ibsta,ibend
        nna = nna+1
        nnb = nn0+iasta-1
        valuelptmp1 = vector1(nna)
        valuelptmp2 = vector2(nna)
        do ia=iasta,min(iaend,ib-1)
          valuelp1 = value_lpext(ii)
          valuelp2 = value_lpext(ii+1)
          mm = mm+1
          nnb = nnb+1
          vector2(mm) = vector2(mm)+valuelptmp1*valuelp1+vector1(nnb)*valuelp2
          vector2(nnb) = vector2(nnb)+vector1(mm)*valuelp2
          valuelptmp2 = valuelptmp2+vector1(mm)*valuelp1
          ii = ii+2
        end do
        vector2(nna) = valuelptmp2
      end do
    end do
  end if
  !write(u6,*) 'st_g2g4b',iplplwei,iplprwei,vector2(137)
  if (logic_g2g4b) then
    ii = ii0
    mm0 = iplprwei
    nn0 = iplplwei+iwt_sm_s_ext
    mm = mm0             !severe_error
    do ismb=1,ng_sm
      isma = Mul(ismb,ism_g2g4)
      if (isma > ismb) cycle
      ibsta = ibsm_ext(ismb)
      ibend = iesm_ext(ismb)
      iasta = ibsm_ext(isma)
      iaend = iesm_ext(isma)
      if (ismb == isma) ibsta = ibsta+1
      nna = nn0+ibsta-1
      do ib=ibsta,ibend
        nna = nna+1
        nnb = nn0+iasta-1
        valuelptmp1 = vector1(nna)
        valuelptmp2 = vector2(nna)
        do ia=iasta,min(iaend,ib-1)
          valuelp2 = value_lpext(ii)
          valuelp1 = value_lpext(ii+1)
          mm = mm+1
          nnb = nnb+1
          vector2(mm) = vector2(mm)+valuelptmp1*valuelp1+vector1(nnb)*valuelp2
          vector2(nnb) = vector2(nnb)+vector1(mm)*valuelp2
          valuelptmp2 = valuelptmp2+vector1(mm)*valuelp1
          ii = ii+2
        end do
        vector2(nna) = valuelptmp2
      end do
    end do
  end if
  ii0 = ii-1

  !write(u6,*) 'st_g36a',iplplwei,iplprwei,vector2(137)
  do icle=1,2
    if (((icle == 1) .and. logic_g36a) .or. ((icle == 2) .and. logic_g36b)) then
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
          vector2(mm) = vector2(mm)+vector1(nn)*value_lpext(ii)
          vector2(nn) = vector2(nn)+vector1(mm)*value_lpext(ii)
          mm = mm+1
          nn = nn+1
        end do
      end do
    end if

    !write(u6,*) 'st_g35a',iplplwei,iplprwei,vector2(137)
    if ((icle == 1) .and. logic_g35a) then
      mm0 = iplplwei
      nn0 = iplprwei
      lpsta35 = lpsta35a
      lpend35 = lpend35a
      do iii=lpsta35,lpend35,4
        mm = mm0+lpext_wei(iii)
        nn = nn0+lpext_wei(iii+1)
        iij = ii0+lpext_wei(iii+2)
        valuelp = vector2(nn)
        valuelptmp1 = vector1(nn)
        do i=1,lpext_wei(iii+3)
          valtmp = value_lpext(iij)
          vector2(mm) = vector2(mm)+valuelptmp1*valtmp
          valuelp = valuelp+vector1(mm)*valtmp
          iij = iij+1
          mm = mm+1
        end do
        vector2(nn) = valuelp
      end do
    else if ((icle == 2) .and. logic_g35b) then
      mm0 = iplprwei
      nn0 = iplplwei
      lpsta35 = lpsta35b
      lpend35 = lpend35b
      do iii=lpsta35,lpend35,4
        mm = mm0+lpext_wei(iii)
        nn = nn0+lpext_wei(iii+1)
        iij = ii0+lpext_wei(iii+2)
        valuelp = vector2(nn)
        valuelptmp1 = vector1(nn)
        do i=1,lpext_wei(iii+3)
          valtmp = -value_lpext(iij)
          vector2(mm) = vector2(mm)+valuelptmp1*valtmp
          valuelp = valuelp+vector1(mm)*valtmp
          iij = iij+1
          mm = mm+1
        end do
        vector2(nn) = valuelp      !severe_error
      end do
    end if

    !write(u6,*) 'st_g34',iplplwei,iplprwei,vector2(137)
    if (((icle == 1) .and. logic_g34a) .or. ((icle == 2) .and. logic_g34b)) then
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
          valuetmp = -value_lpext(iij)
          vector2(mm) = vector2(mm)+valuelptmp1*valuetmp
          valuelp = valuelp+vector1(mm)*valuetmp
          iij = iij+1
          mm = mm+1
        end do
        vector2(nn) = valuelp
      end do
    end if
    ii0 = ii0+nvalue_space_ss
  end do

end do

end subroutine inn_ext_st_loop_unpack
