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

subroutine inn_ext_tt_loop_unpack_g(iplplwei,iplprwei)

use gugaci_global, only: idownwei_g131415, index_lpext, index_lpext1, logic_g1415, logic_g34a, logic_g34b, logic_g35a, logic_g35b, &
                         logic_g36a, logic_g36b, lpend34a, lpend34b, lpend35a, lpend35b, lpend36a, lpend36b, lpext_wei, lpsta34a, &
                         lpsta34b, lpsta35a, lpsta35b, lpsta36a, lpsta36b, nvalue_space_ss, value_lpext, value_lpext1, vector1, &
                         vector2
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: iplplwei, iplprwei
integer(kind=iwp) :: i, icle, ii, ii0, iii, iij, ilwtmp, indexlp, indexlp1, irwtmp, lpend34, lpend35, lpend36, lpsta34, lpsta35, &
                     lpsta36, mm, mm0, nn, nn0
real(kind=wp) :: valuelp, valuelp1

!write(u6,*) '  tt_test 1/2'
ii = 1
if (logic_g1415) then
  mm = iplplwei
  nn = iplprwei

  do i=1,idownwei_g131415
    mm = mm+1
    nn = nn+1
    indexlp = index_lpext(ii)
    !if (indexlp /= 0) then
    valuelp = value_lpext(ii)
    vector2(indexlp) = vector2(indexlp)+vector1(mm)*vector1(nn)*valuelp
    !end if
    indexlp1 = index_lpext1(ii)
    !if (indexlp1 /= 0) then
    valuelp1 = value_lpext1(ii)
    vector2(indexlp1) = vector2(indexlp1)+vector1(mm)*vector1(nn)*valuelp1
    !end if

    ii = ii+1

    indexlp = index_lpext(ii)
    if (indexlp /= 0) then
      valuelp = value_lpext(ii)
      vector2(indexlp) = vector2(indexlp)+vector1(mm)*vector1(nn)*valuelp
    end if
    indexlp1 = index_lpext1(ii)
    if (indexlp1 /= 0) then
      valuelp1 = value_lpext1(ii)
      vector2(indexlp1) = vector2(indexlp1)+vector1(mm)*vector1(nn)*valuelp1
    end if
    ii = ii+1
  end do
end if

ii0 = ii-1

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
        indexlp = index_lpext(ii)
        !if (indexlp /= 0) then
        valuelp = value_lpext(ii)
        vector2(indexlp) = vector2(indexlp)+vector1(mm)*vector1(nn)*valuelp
        !end if
        indexlp1 = index_lpext1(ii)
        !if (indexlp1 /= 0) then
        valuelp1 = value_lpext1(ii)
        vector2(indexlp1) = vector2(indexlp1)+vector1(mm)*vector1(nn)*valuelp1
        !end if
        mm = mm+1
        nn = nn+1
      end do
    end do
  end if

  if (((icle == 1) .and. logic_g35a) .or. ((icle == 2) .and. logic_g35b)) then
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

      do i=1,lpext_wei(iii+3)
        indexlp = index_lpext(iij)
        !if (indexlp /= 0) then
        valuelp = -value_lpext(iij)
        vector2(indexlp) = vector2(indexlp)+vector1(mm)*vector1(nn)*valuelp
        !end if
        indexlp1 = index_lpext1(iij)
        !if (indexlp1 /= 0) then
        valuelp1 = -value_lpext1(iij)
        vector2(indexlp1) = vector2(indexlp1)+vector1(mm)*vector1(nn)*valuelp1
        !end if

        iij = iij+1
        mm = mm+1
      end do
    end do
  end if
  !cycle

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

      do i=1,lpext_wei(iii+3)
        indexlp = index_lpext(iij)
        !if (indexlp /= 0) then
        valuelp = value_lpext(iij)
        vector2(indexlp) = vector2(indexlp)+vector1(mm)*vector1(nn)*valuelp
        !end if
        indexlp1 = index_lpext1(iij)
        !if (indexlp1 /= 0) then
        valuelp1 = value_lpext1(iij)
        vector2(indexlp1) = vector2(indexlp1)+vector1(mm)*vector1(nn)*valuelp1
        !end if

        iij = iij+1
        mm = mm+1
      end do
    end do
  end if
  ii0 = ii0+nvalue_space_ss
end do

end subroutine inn_ext_tt_loop_unpack_g
