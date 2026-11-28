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

subroutine st_head_dbl_tail_act(lra)

use gugaci_global, only: jb_sys, jml, jmr, jpel, jper, just, jwl, jwr, line, lrs, lsm_inn, norb_dz, norb_frz, w1, w1_st
use Symmetry_Info, only: Mul
use Constants, only: Zero
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: lra
integer(kind=iwp) :: iwds, iwdt, jmlr, lmi, lmij, lmj, lmk, lri, lrj, lrk, ni
real(kind=wp) :: vlop0, vlop1, w1st1, w1st2, w1st3, w1st4, wl, wl1

! st(2-1) ar(02)-bl(32)-
! st(2-2) (22)ar(13)-bl(32)-
! st(2-4) ar(23)-c'(12)-bl(32)-
! st(2-4) ar(23)-bl(32)-c'(12)-
! st(2-5) (22)drl(12)-
! st(2-6) drl(22)-c"(12)-
do lri=norb_frz+1,norb_dz
  lmi = lsm_inn(lri)
  do lrj=lri+1,norb_dz
    lmj = lsm_inn(lrj)
    lmij = Mul(lmi,lmj)
    lmij = Mul(lmij,1)
    if ((jml == jmr) .and. (lmij == jml)) then
      iwds = just(lri,lrj)
      iwdt = iwds
      ! st(2-5) (22)drl(12)-
      vlop1 = w1*w1_st(5)             !d2-5
      vlop0 = Zero
      !lrj,lra
      if (line == 26) call comp_loop(9,lrj,0,0,lra,vlop0,vlop1,wl)
      !lrj,lrs,lra
      if (line == 28) call comp_loop(12,lrj,0,lrs,lra,vlop0,vlop1,wl)
      !lrj,lrs,lra
      if (line == 29) call comp_loop(11,lrj,0,lrs,lra,vlop0,vlop1,wl)
      ! st(2-6) drl(22)-c"(12)-
      vlop1 = w1*w1_st(6)             !d2-6
      vlop0 = Zero
      !lri,lra
      if (line == 26) call comp_loop(9,lri,0,0,lra,vlop0,vlop1,wl1)
      !lri,lrs,lra
      if (line == 28) call comp_loop(12,lri,0,lrs,lra,vlop0,vlop1,wl1)
      !lri,lrs,lra
      if (line == 29) call comp_loop(11,lri,0,lrs,lra,vlop0,vlop1,wl1)
      wl = wl+wl1
      !list = list3(lra,lrb,lri)
      !wl = wl-vlop1*vint_ci(list)    !4.3 vlop0=0        !!!!!
      call prodab(3,jpel,iwds,iwdt,jwl,jwr,wl,jper)
      ! st(2-7) drl(12)-c"(22)-
      if (jb_sys > 0) then
        iwds = just(lrj,lri)
        iwdt = just(lri,lrj)
        vlop1 = w1*w1_st(7)
        vlop0 = Zero             !d2-6
        !list = list3(lra,lrb,lri)
        !wl = wl-vlop1*vint_ci(list)    !4.3 vlop0=0        !!!!!
        !lri,lra
        if (line == 26) call comp_loop(9,lri,0,0,lra,vlop0,vlop1,wl)
        !lri,lrs,lra
        if (line == 28) call comp_loop(12,lri,0,lrs,lra,vlop0,vlop1,wl)
        !lri,lrs,lra
        if (line == 29) call comp_loop(11,lri,0,lrs,lra,vlop0,vlop1,wl)
        call prodab(3,jpel,iwds,iwdt,jwl,jwr,wl,jper)
      end if
    end if

    jmlr = Mul(jml,jmr)
    if (lmij /= jmlr) cycle
    w1st1 = w1_st(1)
    w1st2 = w1_st(2)
    w1st3 = w1_st(3)
    w1st4 = w1_st(4)
    ni = mod(lrj-lri,2)
    if (ni == 0) then
      w1st1 = -w1st1
      w1st2 = -w1st2
      w1st3 = -w1st3
      w1st4 = -w1st4
    end if
    if (jml == 1) then
      ! st(2-1) ar(02)-bl(32)-
      iwds = just(lri,lri)
      iwdt = just(lri,lrj)
      vlop1 = w1*w1st1
      vlop0 = Zero
      !list = list4(lri,lrj,lra,lrb)
      !lri,lrj,lra
      if (line == 26) call comp_loop(5,lri,lrj,lrs,lra,vlop0,vlop1,wl)
      !lri,lrj,lrs,lra
      if (line == 28) call comp_loop(7,lri,lrj,lrs,lra,vlop0,vlop1,wl)
      !lri,lrj,lrs,lra
      if (line == 29) call comp_loop(6,lri,lrj,lrs,lra,vlop0,vlop1,wl)
      !wl = -vlop1*vint_ci(list)    !1.1 vlop0=0        !!!!!
      call prodab(3,jpel,iwds,iwdt,jwl,jwr,wl,jper)
    end if

    ! st(2-2) (22)ar(13)-bl(32)-
    vlop1 = w1*w1st2
    !wl = -vlop1*vint_ci(list)    !1.1
    vlop0 = Zero
    !lri,lrj,lra
    if (line == 26) call comp_loop(5,lri,lrj,lrs,lra,vlop0,vlop1,wl)
    !lri,lrj,lrs,lra
    if (line == 28) call comp_loop(7,lri,lrj,lrs,lra,vlop0,vlop1,wl)
    !lri,lrj,lrs,lra
    if (line == 29) call comp_loop(6,lri,lrj,lrs,lra,vlop0,vlop1,wl)
    do lrk=norb_frz+1,lri-1
      lmk = lsm_inn(lrk)
      if (Mul(lmk,lmi) /= jml) cycle
      if (Mul(lmk,lmj) /= jmr) cycle
      iwds = just(lrk,lri)
      iwdt = just(lrk,lrj)
      call prodab(3,jpel,iwds,iwdt,jwl,jwr,wl,jper)
    end do
    ! st(2-3) ar(13)-bl(32)-c'(22)-
    ! st(2-4) ar(23)-bl(32)-c'(12)-
    vlop1 = w1*w1st4
    vlop0 = Zero
    !lri,lrj,lra
    if (line == 26) call comp_loop(5,lri,lrj,lrs,lra,vlop0,vlop1,wl)
    !lri,lrj,lrs,lra
    if (line == 28) call comp_loop(7,lri,lrj,lrs,lra,vlop0,vlop1,wl)
    !lri,lrj,lrs,lra
    if (line == 29) call comp_loop(6,lri,lrj,lrs,lra,vlop0,vlop1,wl)
    !wl = -vlop1*vint_ci(list)    !1.1 vlop0=0
    if (jb_sys > 0) then
      vlop1 = w1*w1st3
      vlop0 = Zero
      !lri,lrj,lra
      if (line == 26) call comp_loop(5,lri,lrj,lrs,lra,vlop0,vlop1,wl1)
      !lri,lrj,lrs,lra
      if (line == 28) call comp_loop(7,lri,lrj,lrs,lra,vlop0,vlop1,wl1)
      !lri,lrj,lrs,lra
      if (line == 29) call comp_loop(6,lri,lrj,lrs,lra,vlop0,vlop1,wl1)
    end if
    !wl1 = -vlop1*vint_ci(list)
    do lrk=lrj+1,norb_dz
      lmk = lsm_inn(lrk)
      if (Mul(lmk,lmi) /= jml) cycle
      if (Mul(lmk,lmj) /= jmr) cycle
      iwds = just(lri,lrk)
      iwdt = just(lrj,lrk)
      call prodab(3,jpel,iwds,iwdt,jwl,jwr,wl,jper)
      if (jb_sys > 0) then
        iwds = just(lrk,lri)
        call prodab(3,jpel,iwds,iwdt,jwl,jwr,wl1,jper)
      end if
    end do
    ! st(2-4) ar(23)-c'(12)-bl(32)-
    do lrk=lri+1,lrj-1
      lmk = lsm_inn(lrk)
      if (Mul(lmk,lmi) /= jml) cycle
      if (Mul(lmk,lmj) /= jmr) cycle
      iwds = just(lri,lrk)
      iwdt = just(lrk,lrj)
      call prodab(3,jpel,iwds,iwdt,jwl,jwr,-wl,jper)
      ! st(2-3) ar(13)-c'(22)-bl(32)-
      if (jb_sys > 0) then
        iwds = just(lrk,lri)
        call prodab(3,jpel,iwds,iwdt,jwl,jwr,-wl1,jper)
      end if
    end do
  end do
end do

end subroutine st_head_dbl_tail_act
