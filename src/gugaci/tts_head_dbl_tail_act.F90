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

subroutine tts_head_dbl_tail_act(lra)

use gugaci_global, only: jml, jmr, jpel, jper, just, jwl, jwr, line, lrs, lsm_inn, norb_dz, norb_frz, w1, w1_t1s
use Symmetry_Info, only: Mul
use Constants, only: Zero
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: lra
integer(kind=iwp) :: iwdl, iwdr, lmi, lmij, lmj, lmk, lri, lrj, lrk, ni
real(kind=wp) :: vlop0, vlop1, w1t1s1, w1t1s2, w1t1s3, w1t1s4, w1t1s5, w1t1s6, w1t1s7, wl

! t1s(5-1)   ar(13)-bl(10)-
! t1s(5-2)   ar(13)-bl(32)-
! t1s(5-2)   ar(13)-c'(11)-bl(32)-
! t1s(5-3)   ar(13)-bl(31)-c"(12)-
! t1s(5-4)   ar(13)-bl(32)-c"(11)-
! t1s(5-5)   drl(12)-
! t1s(5-6)   drl(12)-c"(12)-
! t1s(5-7)   drl(12)-c"(11)-
do lri=norb_frz+1,norb_dz
  lmi = lsm_inn(lri)
  do lrj=lri+1,norb_dz
    lmj = lsm_inn(lrj)
    lmij = Mul(lmi,lmj)
    w1t1s1 = w1_t1s(1)
    w1t1s2 = w1_t1s(2)
    w1t1s3 = w1_t1s(3)
    w1t1s4 = w1_t1s(4)
    w1t1s5 = w1_t1s(5)
    w1t1s6 = w1_t1s(6)
    w1t1s7 = w1_t1s(7)
    ni = mod(lrj-lri,2)
    if (ni == 0) then
      w1t1s1 = -w1t1s1
      w1t1s2 = -w1t1s2
      w1t1s3 = -w1t1s3
      w1t1s4 = -w1t1s4
      !w1t1s5 = -w1t1s5
      !w1t1s6 = -w1t1s6
      !w1t1s7 = -w1t1s7
    end if
    !list = list3(lri,lrj,lrb)
    if ((jml == lmij) .and. (jmr == 1)) then
      ! t1s(5-1)   ar(13)-bl(10)-
      vlop1 = w1*w1t1s1
      vlop0 = Zero
      !lri,lrj,lra
      if (line == 26) call comp_loop(5,lri,lrj,lrs,lra,vlop0,vlop1,wl)
      !lri,lrj,lrs,lra
      if (line == 28) call comp_loop(7,lri,lrj,lrs,lra,vlop0,vlop1,wl)
      !lri,lrj,lrs,lra
      if (line == 29) call comp_loop(6,lri,lrj,lrs,lra,vlop0,vlop1,wl)
      !wl = -vlop1*vint_ci(list)
      iwdl = just(lri,lrj)
      iwdr = just(lrj,lrj)
      call prodab(3,jpel,iwdl,iwdr,jwl,jwr,wl,jper)
    end if
    vlop1 = w1*w1t1s2
    vlop0 = Zero
    !lri,lrj,lra
    if (line == 26) call comp_loop(5,lri,lrj,lrs,lra,vlop0,vlop1,wl)
    !lri,lrj,lrs,lra
    if (line == 28) call comp_loop(7,lri,lrj,lrs,lra,vlop0,vlop1,wl)
    !lri,lrj,lrs,lra
    if (line == 29) call comp_loop(6,lri,lrj,lrs,lra,vlop0,vlop1,wl)
    !wl = -vlop1*vint_ci(list)
    do lrk=norb_frz+1,lri-1
      lmk = lsm_inn(lrk)
      ! t1s(5-2)   (11)ar(13)-bl(32)-
      if ((jml /= Mul(lmk,lmi)) .or. (jmr /= Mul(lmk,lmj))) cycle
      !vlop1 = w1*w1t1s2
      !wl = -vlop1*vint_ci(list)
      iwdl = just(lrk,lri)
      iwdr = just(lrj,lrk)
      call prodab(3,jpel,iwdl,iwdr,jwl,jwr,wl,jper)
    end do
    do lrk=lri+1,lrj-1
      lmk = lsm_inn(lrk)
      ! t1s(5-2)   ar(13)-c'(11)-bl(32)-
      if ((jml /= Mul(lmi,lmk)) .or. (jmr /= Mul(lmk,lmj))) cycle
      !vlop1 = w1*w1t1s2
      !wl = -vlop1*vint_ci(list)
      iwdl = just(lri,lrk)
      iwdr = just(lrj,lrk)
      call prodab(3,jpel,iwdl,iwdr,jwl,jwr,-wl,jper)
    end do
    vlop1 = w1*w1t1s3
    vlop0 = Zero
    !lri,lrj,lra
    if (line == 26) call comp_loop(5,lri,lrj,lrs,lra,vlop0,vlop1,wl)
    !lri,lrj,lrs,lra
    if (line == 28) call comp_loop(7,lri,lrj,lrs,lra,vlop0,vlop1,wl)
    !lri,lrj,lrs,lra
    if (line == 29) call comp_loop(6,lri,lrj,lrs,lra,vlop0,vlop1,wl)
    do lrk=lrj+1,norb_dz
      lmk = lsm_inn(lrk)
      ! t1s(5-3)   ar(13)-bl(31)-c"(12)-
      if ((jml /= Mul(lmi,lmk)) .or. (jmr /= Mul(lmj,lmk))) cycle
      !vlop1 = w1*w1t1s3
      !wl = -vlop1*vint_ci(list)
      iwdl = just(lri,lrk)
      iwdr = just(lrk,lrj)
      call prodab(3,jpel,iwdl,iwdr,jwl,jwr,wl,jper)
    end do
    vlop1 = w1*w1t1s4
    vlop0 = Zero
    !lri,lrj,lra
    if (line == 26) call comp_loop(5,lri,lrj,lrs,lra,vlop0,vlop1,wl)
    !lri,lrk,lrs,lra
    if (line == 28) call comp_loop(7,lri,lrj,lrs,lra,vlop0,vlop1,wl)
    !lri,lrk,lrs,lra
    if (line == 29) call comp_loop(6,lri,lrj,lrs,lra,vlop0,vlop1,wl)
    !wl = -vlop1*vint_ci(list)
    do lrk=lrj+1,norb_dz
      lmk = lsm_inn(lrk)
      ! t1s(5-4)   ar(13)-bl(32)-c"(11)-
      if ((jml /= Mul(lmi,lmk)) .or. (jmr /= Mul(lmj,lmk))) cycle
      iwdl = just(lri,lrk)
      iwdr = just(lrj,lrk)
      call prodab(3,jpel,iwdl,iwdr,jwl,jwr,wl,jper)
    end do
    if ((lmij == jml) .and. (lmij == jmr)) then
      ! t1s(5-5)   (11)drl(12)-
      vlop1 = w1*w1t1s5
      vlop0 = Zero
      !lrj,lra
      if (line == 26) call comp_loop(9,lrj,0,0,lra,vlop0,vlop1,wl)
      !lrj,lrs,lra
      if (line == 28) call comp_loop(12,lrj,0,lrs,lra,vlop0,vlop1,wl)
      !lrj,lrs,lra
      if (line == 29) call comp_loop(11,lrj,0,lrs,lra,vlop0,vlop1,wl)
      !wl = -vlop1*voint(lrb,lrj)
      iwdl = just(lri,lrj)
      iwdr = just(lrj,lri)
      call prodab(3,jpel,iwdl,iwdr,jwl,jwr,wl,jper)
      ! t1s(5-6)   drl(11)-c"(12)-
      vlop1 = w1*w1t1s6
      vlop0 = Zero
      !lri,lra
      if (line == 26) call comp_loop(9,lri,0,0,lra,vlop0,vlop1,wl)
      !lri,lrs,lra
      if (line == 28) call comp_loop(12,lri,0,lrs,lra,vlop0,vlop1,wl)
      !lri,lrs,lra
      if (line == 29) call comp_loop(11,lri,0,lrs,lra,vlop0,vlop1,wl)
      !wl = -vlop1*voint(lrb,lri)
      iwdl = just(lri,lrj)
      iwdr = just(lrj,lri)
      call prodab(3,jpel,iwdl,iwdr,jwl,jwr,wl,jper)
      ! t1s(5-7)   drl(12)-c"(11)-
      vlop1 = w1*w1t1s7
      vlop0 = Zero
      !lri,lra
      if (line == 26) call comp_loop(9,lri,0,0,lra,vlop0,vlop1,wl)
      !lri,lrs,lra
      if (line == 28) call comp_loop(12,lri,0,lrs,lra,vlop0,vlop1,wl)
      !lri,lrs,lra
      if (line == 29) call comp_loop(11,lri,0,lrs,lra,vlop0,vlop1,wl)
      !wl = -vlop1*voint(lrb,lri)
      iwdl = just(lri,lrj)
      iwdr = iwdl
      call prodab(3,jpel,iwdl,iwdr,jwl,jwr,wl,jper)
    end if
  end do
end do

end subroutine tts_head_dbl_tail_act
