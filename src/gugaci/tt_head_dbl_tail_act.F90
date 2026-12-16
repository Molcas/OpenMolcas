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

subroutine tt_head_dbl_tail_act(lra)

use gugaci_global, only: jml, jmr, jpad, jpadl, jpel, jper, just, jwl, jwr, line, lrs, lsm_inn, norb_dz, norb_frz, w0, w0_tt, w1, &
                         w1_tt
use Symmetry_Info, only: Mul
use Constants, only: Zero
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: lra
integer(kind=iwp) :: iwdl, iwdr, jmlr, lmi, lmij, lmj, lmk, lmki, lmkj, lri, lrj, lrk, ni
real(kind=wp) :: vlop0, vlop1, w0tt1, w0tt2, w0tt3, w1tt1, w1tt2, wl, wltmp

! tt(11-1) (22)ar(23)-bl(32)-
! tt(11-1) ar(23)-c'(22)-bl(32)-
! tt(11-1) ar(23)-bl(32)-c"(22)-
! tt(11-2) (22)drl(22)-
! tt(11-2) drl(22)-c"(22)-
! tt(11-3) (22)drl(33)-
! tt(11-3) drl(33)-c"(22)-
! tt(11-3) drl(33)-c"(22)-c"(22)-
do lri=norb_frz+1,norb_dz-1
  lmi = lsm_inn(lri)
  do lrj=lri+1,norb_dz
    lmj = lsm_inn(lrj)
    lmij = Mul(lmi,lmj)
    jmlr = Mul(jml,jmr)
    if (lmij /= jmlr) cycle
    w0tt1 = w0_tt(1)
    w1tt1 = w1_tt(1)
    ni = mod(lrj-lri,2)
    if (ni == 0) then
      w0tt1 = -w0tt1
      w1tt1 = -w1tt1
    end if
    !list = list3(lri,lrj,lrb)
    vlop0 = w0*w0tt1
    vlop1 = w1*w1tt1
    !lri,lrj,lra
    if (line == 26) call comp_loop(5,lri,lrj,lrs,lra,vlop0,vlop1,wl)
    !lri,lrj,lrs,lra
    if (line == 28) call comp_loop(7,lri,lrj,lrs,lra,vlop0,vlop1,wl)
    !lri,lrj,lrs,lra
    if (line == 29) call comp_loop(6,lri,lrj,lrs,lra,vlop0,vlop1,wl)
    !wl = (vlop0-vlop1)*vint_ci(list)-2*vlop0*vint_ci(list+1)
    ! tt(11-1) (22)ar(23)-bl(32)-
    do lrk=norb_frz+1,lri-1
      lmk = lsm_inn(lrk)
      lmki = Mul(lmk,lmi)
      lmkj = Mul(lmk,lmj)
      if ((lmki == jml) .and. (lmkj == jmr)) then
        iwdl = just(lrk,lri)
        iwdr = just(lrk,lrj)
        call prodab(3,jpel,iwdl,iwdr,jwl,jwr,wl,jper)
      end if
    end do
    ! tt(11-1) ar(23)-bl(32)-c"(22)-    act -c"-
    do lrk=lrj+1,norb_dz
      lmk = lsm_inn(lrk)
      lmki = Mul(lmk,lmi)
      lmkj = Mul(lmk,lmj)
      if ((lmki == jml) .and. (lmkj == jmr)) then
        iwdl = just(lri,lrk)
        iwdr = just(lrj,lrk)
        call prodab(3,jpel,iwdl,iwdr,jwl,jwr,wl,jper)
      end if
    end do
    ! tt(11-1) ar(23)-c'(22)-bl(32)-    act -c"-
    do lrk=lri+1,lrj-1
      lmk = lsm_inn(lrk)
      lmki = Mul(lmk,lmi)
      lmkj = Mul(lmk,lmj)
      if ((lmki == jml) .and. (lmkj == jmr)) then
        iwdl = just(lri,lrk)
        iwdr = just(lrk,lrj)
        call prodab(3,jpel,iwdl,iwdr,jwl,jwr,-wl,jper)
      end if
    end do
  end do
end do

if (jpad /= jpadl) return
if (jwl >= jwr) return

w0tt2 = w0_tt(2)
w1tt2 = w1_tt(2)
w0tt3 = w0_tt(3)

do lri=norb_frz+1,norb_dz-1
  lmi = lsm_inn(lri)
  do lrj=lri+1,norb_dz
    lmj = lsm_inn(lrj)
    lmij = Mul(lmi,lmj)
    if ((lmij /= jml) .or. (lmij /= jmr)) cycle
    if (jwl >= jwr) cycle
    ! tt(11-2) (22)drl(22)-
    ! tt(11-2) drl(22)-c"(22)-
    iwdl = just(lri,lrj)
    iwdr = iwdl
    vlop0 = w0*w0tt2
    vlop1 = w1*w1tt2
    !lrj,lra
    if (line == 26) call comp_loop(9,lrj,0,0,lra,vlop0,vlop1,wl)
    !lrj,lrs,lra
    if (line == 28) call comp_loop(12,lrj,0,lrs,lra,vlop0,vlop1,wl)
    !lrj,lrs,lra
    if (line == 29) call comp_loop(11,lrj,0,lrs,lra,vlop0,vlop1,wl)
    !lri,lra
    if (line == 26) call comp_loop(9,lri,0,0,lra,vlop0,vlop1,wltmp)
    !lri,lrs,lra
    if (line == 28) call comp_loop(12,lri,0,lrs,lra,vlop0,vlop1,wltmp)
    !lri,lrs,lra
    if (line == 29) call comp_loop(11,lri,0,lrs,lra,vlop0,vlop1,wltmp)
    wl = wl+wltmp
    !wl = (vlop0-vlop1)*(voint(lrb,lri)+voint(lrb,lrj))
    vlop0 = w0*w0tt3
    vlop1 = Zero
    do lrk=1,norb_dz
      if (lrk == lri) cycle
      if (lrk == lrj) cycle
      ! tt(11-3) drl(33)-c"(22)-c"(22)-
      ! tt(11-3) (22)drl(33)-c"(22)-
      ! tt(11-3) (22)(22)drl(33)-
      !lrk,lra
      if (line == 26) call comp_loop(9,lrk,0,0,lra,vlop0,vlop1,wltmp)
      !lrk,lrs,lra
      if (line == 28) call comp_loop(12,lrk,0,lrs,lra,vlop0,vlop1,wltmp)
      !lrk,lrs,lra
      if (line == 29) call comp_loop(11,lrk,0,lrs,lra,vlop0,vlop1,wltmp)
      wl = wl+wltmp
    end do
    call prodab(3,jpel,iwdl,iwdr,jwl,jwr,wl,jper)
  end do
end do

end subroutine tt_head_dbl_tail_act
