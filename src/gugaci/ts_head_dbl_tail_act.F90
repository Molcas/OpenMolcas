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

subroutine ts_head_dbl_tail_act(lra)

use gugaci_global, only: jb_sys, jml, jmr, jpel, jper, just, jwl, jwr, line, lrs, lsm_inn, norb_dz, norb_frz, w1, w1_ts
use Symmetry_Info, only: Mul
use Constants, only: Zero
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: lra
integer(kind=iwp) :: iwds, iwdt, lmas, lmi, lmij, lmj, lmk, lri, lrj, lrk, ni
real(kind=wp) :: vlop0, vlop1, w1ts1, w1ts2, w1ts3, w1ts4, wl

! ts(3-1) ar(23)-bl(20)-
! ts(3-2) (22)ar(23)-bl(31)-
! ts(3-2) ar(23)-c'(22)-bl(31)-
! ts(3-3) ar(23)-bl(31)-c"(22)-
! ts(3-4) ar(23)-bl(32)-c"(21)-
lmas = Mul(lsm_inn(lra),lsm_inn(lrs))
do lri=norb_frz+1,norb_dz
  lmi = lsm_inn(lri)
  do lrj=lri+1,norb_dz
    lmj = lsm_inn(lrj)
    lmij = Mul(lmi,lmj)
    if (lmas /= lmij) cycle
    w1ts1 = w1_ts(1)
    w1ts2 = w1_ts(2)
    w1ts3 = w1_ts(3)
    w1ts4 = w1_ts(4)
    ni = mod(lrj-lri,2)
    if (ni == 0) then
      w1ts1 = -w1ts1
      w1ts2 = -w1ts2
      w1ts3 = -w1ts3
      w1ts4 = -w1ts4
    end if
    !list = list3(lri,lrj,lrb)
    !-------------------------------------------------------------------
    ! ts(3-1) ar(23)-bl(20)-
    if ((jmr == 1) .and. (lmij == jml)) then
      iwdt = just(lri,lrj)
      iwds = just(lrj,lrj)
      vlop1 = w1*w1ts1             !d3-1
      vlop0 = Zero
      !lri,lrj,lra
      if (line == 26) call comp_loop(5,lri,lrj,lrs,lra,vlop0,vlop1,wl)
      !lri,lrj,lrs,lra
      if (line == 28) call comp_loop(7,lri,lrj,lrs,lra,vlop0,vlop1,wl)
      !lri,lrj,lrs,lra
      if (line == 29) call comp_loop(6,lri,lrj,lrs,lra,vlop0,vlop1,wl)
      !wl = -vlop1*(vint_ci(list))    !2.2 vlop0=0
      call prodab(3,jpel,iwdt,iwds,jwl,jwr,wl,jper)
    end if
    !-------------------------------------------------------------------
    vlop1 = w1*w1ts2             !d3-2
    vlop0 = Zero
    !lri,lrj,lra
    if (line == 26) call comp_loop(5,lri,lrj,lrs,lra,vlop0,vlop1,wl)
    !lri,lrj,lrs,lra
    if (line == 28) call comp_loop(7,lri,lrj,lrs,lra,vlop0,vlop1,wl)
    !lri,lrj,lrs,lra
    if (line == 29) call comp_loop(6,lri,lrj,lrs,lra,vlop0,vlop1,wl)
    !wl = -vlop1*(vint_ci(list))    !2.2 vlop0=0
    ! ts(3-2) (22)ar(23)-bl(31)-
    do lrk=norb_frz+1,lri-1
      lmk = lsm_inn(lrk)
      if ((Mul(lmk,lmi) /= jml) .or. (Mul(lmk,lmj) /= jmr)) cycle
      iwdt = just(lrk,lri)
      iwds = just(lrk,lrj)
      call prodab(3,jpel,iwdt,iwds,jwl,jwr,wl,jper)
    end do
    ! ts(3-2) ar(23)-c'(22)-bl(31)-
    do lrk=lri+1,lrj-1
      lmk = lsm_inn(lrk)
      if ((Mul(lmk,lmi) /= jml) .or. (Mul(lmk,lmj) /= jmr)) cycle
      iwdt = just(lri,lrk)
      iwds = just(lrk,lrj)
      call prodab(3,jpel,iwdt,iwds,jwl,jwr,-wl,jper)
    end do
    !-------------------------------------------------------------------
    ! ts(3-4) ar(23)-bl(32)-c"(21)-
    vlop1 = w1*w1ts4             !d3-4
    vlop0 = Zero
    !lri,lrj,lra
    if (line == 26) call comp_loop(5,lri,lrj,lrs,lra,vlop0,vlop1,wl)
    !lri,lrj,lrs,lra
    if (line == 28) call comp_loop(7,lri,lrj,lrs,lra,vlop0,vlop1,wl)
    !lri,lrj,lrs,lra
    if (line == 29) call comp_loop(6,lri,lrj,lrs,lra,vlop0,vlop1,wl)
    do lrk=lrj+1,norb_dz
      lmk = lsm_inn(lrk)
      if ((Mul(lmk,lmi) /= jml) .or. (Mul(lmk,lmj) /= jmr)) cycle
      iwdt = just(lri,lrk)
      iwds = just(lrj,lrk)
      call prodab(3,jpel,iwdt,iwds,jwl,jwr,wl,jper)
    end do
    !-------------------------------------------------------------------
    ! ts(3-3) ar(23)-bl(31)-c"(22)-
    if (jb_sys > 0) then
      vlop1 = w1*w1ts3             !d3-4
      vlop0 = Zero
      !lri,lrj,lra
      if (line == 26) call comp_loop(5,lri,lrj,lrs,lra,vlop0,vlop1,wl)
      !lri,lrj,lrs,lra
      if (line == 28) call comp_loop(7,lri,lrj,lrs,lra,vlop0,vlop1,wl)
      !lri,lrj,lrs,lra
      if (line == 29) call comp_loop(6,lri,lrj,lrs,lra,vlop0,vlop1,wl)
      !wl = -vlop1*vint_ci(list)    !2.2 vlop0=0
      do lrk=lrj+1,norb_dz
        lmk = lsm_inn(lrk)
        if ((Mul(lmk,lmi) /= jml) .or. (Mul(lmk,lmj) /= jmr)) cycle
        iwdt = just(lri,lrk)
        iwds = just(lrk,lrj)
        call prodab(3,jpel,iwdt,iwds,jwl,jwr,wl,jper)
      end do
    end if
  end do
end do

end subroutine ts_head_dbl_tail_act
