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

subroutine stt_head_dbl_tail_act(lra)

use gugaci_global, only: jml, jmr, jpel, jper, just, jwl, jwr, line, lrs, lsm_inn, norb_dz, norb_frz, w1, w1_st1
use Symmetry_Info, only: Mul
use Constants, only: Zero
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: lra
integer(kind=iwp) :: iwdl, iwdr, lmi, lmij, lmj, lmk, lri, lrj, lrk, ni
real(kind=wp) :: vlop0, vlop1, w1st1, w1st2, w1st3, w1st4, wl

! st1(4-1) ar(01)-bl(31)-
! st1(4-2) (11)ar(23)-bl(31)-
! st1(4-3) ar(13)-c'(21)-bl(31)-
! st1(4-3) ar(13)-bl(31)-c"(21)-
! st1(4-4) ar(23)-c'(11)-bl(31)-
! st1(4-4) ar(23)-bl(31)-c"(11)-
do lri=norb_frz+1,norb_dz-1
  lmi = lsm_inn(lri)
  do lrj=lri+1,norb_dz
    lmj = lsm_inn(lrj)
    lmij = Mul(lmi,lmj)
    w1st1 = w1_st1(1)
    w1st2 = w1_st1(2)
    w1st3 = w1_st1(3)
    w1st4 = w1_st1(4)
    ni = mod(lrj-lri,2)
    if (ni == 0) then
      w1st1 = -w1st1
      w1st2 = -w1st2
      w1st3 = -w1st3
      w1st4 = -w1st4
    end if
    !list = list3(lri,lrj,lrb)
    if ((jml == 1) .and. (lmij == jmr)) then
      ! st1(4-1) ar(01)-bl(31)-
      iwdl = just(lri,lri)
      iwdr = just(lri,lrj)
      vlop1 = w1*w1st1
      vlop0 = Zero
      !lri,lrj,lra
      if (line == 26) call comp_loop(5,lri,lrj,lrs,lra,vlop0,vlop1,wl)
      !lri,lrj,lrs,lra
      if (line == 28) call comp_loop(7,lri,lrj,lrs,lra,vlop0,vlop1,wl)
      !lri,lrj,lrs,lra
      if (line == 29) call comp_loop(6,lri,lrj,lrs,lra,vlop0,vlop1,wl)
      !wl = -vlop1*(vint_ci(list))    !2.2 vlop0=0
      call prodab(3,jpel,iwdl,iwdr,jwl,jwr,wl,jper)
    end if
    ! st1(4-2) (11)ar(23)-bl(31)-
    vlop1 = w1*w1st2
    vlop0 = Zero
    !lri,lrj,lra
    if (line == 26) call comp_loop(5,lri,lrj,lrs,lra,vlop0,vlop1,wl)
    !lri,lrj,lrs,lra
    if (line == 28) call comp_loop(7,lri,lrj,lrs,lra,vlop0,vlop1,wl)
    !lri,lrj,lrs,lra
    if (line == 29) call comp_loop(6,lri,lrj,lrs,lra,vlop0,vlop1,wl)
    do lrk=norb_frz+1,lri-1
      lmk = lsm_inn(lrk)
      if ((Mul(lmk,lmi) /= jml) .or. (Mul(lmk,lmj) /= jmr)) cycle
      !wl = -vlop1*vint_ci(list)
      iwdl = just(lri,lrk)
      iwdr = just(lrk,lrj)
      call prodab(3,jpel,iwdl,iwdr,jwl,jwr,wl,jper)
    end do
    vlop1 = w1*w1st4
    vlop0 = Zero
    !lri,lrj,lra
    if (line == 26) call comp_loop(5,lri,lrj,lrs,lra,vlop0,vlop1,wl)
    !lri,lrj,lrs,lra
    if (line == 28) call comp_loop(7,lri,lrj,lrs,lra,vlop0,vlop1,wl)
    !lri,lrj,lrs,lra
    if (line == 29) call comp_loop(6,lri,lrj,lrs,lra,vlop0,vlop1,wl)
    ! st1(4-4) ar(23)-c'(11)-bl(31)-
    do lrk=lri+1,lrj-1
      lmk = lsm_inn(lrk)
      if ((Mul(lmi,lmk) /= jml) .or. (Mul(lmk,lmj) /= jmr)) cycle
      iwdl = just(lri,lrk)
      iwdr = just(lrk,lrj)
      call prodab(3,jpel,iwdl,iwdr,jwl,jwr,-wl,jper)
    end do
    ! st1(4-4) ar(23)-bl(31)-c"(11)-
    do lrk=lrj+1,norb_dz
      lmk = lsm_inn(lrk)
      if ((Mul(lmi,lmk) /= jml) .or. (Mul(lmj,lmk) /= jmr)) cycle
      iwdl = just(lri,lrk)
      iwdr = just(lrj,lrk)
      call prodab(3,jpel,iwdl,iwdr,jwl,jwr,wl,jper)
    end do

    vlop1 = w1*w1st3
    vlop0 = Zero
    !lri,lrj,lra
    if (line == 26) call comp_loop(5,lri,lrj,lrs,lra,vlop0,vlop1,wl)
    !lri,lrj,lrs,lra
    if (line == 28) call comp_loop(7,lri,lrj,lrs,lra,vlop0,vlop1,wl)
    !lri,lrj,lrs,lra
    if (line == 29) call comp_loop(6,lri,lrj,lrs,lra,vlop0,vlop1,wl)
    ! st1(4-3) ar(13)-c'(21)-bl(31)-
    do lrk=lri+1,lrj-1
      lmk = lsm_inn(lrk)
      if ((Mul(lmi,lmk) /= jml) .or. (Mul(lmk,lmj) /= jmr)) cycle
      iwdl = just(lrk,lri)
      iwdr = just(lrk,lrj)
      call prodab(3,jpel,iwdl,iwdr,jwl,jwr,-wl,jper)
    end do
    ! st1(4-3) ar(13)-bl(31)-c"(21)-
    do lrk=lrj+1,norb_dz
      lmk = lsm_inn(lrk)
      if ((Mul(lmi,lmk) /= jml) .or. (Mul(lmj,lmk) /= jmr)) cycle
      iwdl = just(lrk,lri)
      iwdr = just(lrj,lrk)
      call prodab(3,jpel,iwdl,iwdr,jwl,jwr,wl,jper)
    end do
  end do
end do

end subroutine stt_head_dbl_tail_act
