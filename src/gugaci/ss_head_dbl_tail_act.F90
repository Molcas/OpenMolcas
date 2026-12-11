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

subroutine ss_head_dbl_tail_act(lra)

use gugaci_global, only: jb_sys, jml, jmr, jpad, jpadl, jpel, jper, just, jwl, jwr, line, lrs, lsm_inn, norb_dz, norb_frz, w0, &
                         w0_ss, w1, w1_ss
use Symmetry_Info, only: Mul
use Constants, only: Zero
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: lra
integer(kind=iwp) :: iwdl, iwdr, jmlr, lmi, lmij, lmj, lmk, lmki, lmkj, lr0, lri, lrj, lrk, ni
real(kind=wp) :: vlop0, vlop1, w0ss1, w0ss10, w0ss11, w0ss12, w0ss13, w0ss14, w0ss15, w0ss16, w0ss17, w0ss18, w0ss2, w0ss20, &
                 w0ss3, w0ss4, w0ss5, w0ss6, w0ss7, w0ss8, w0ss9, w1ss1, w1ss10, w1ss11, w1ss12, w1ss13, w1ss14, w1ss15, w1ss16, &
                 w1ss17, w1ss18, w1ss2, w1ss3, w1ss4, w1ss5, w1ss6, w1ss7, w1ss8, w1ss9, wl, wl1, wl2, wl3, wl4

w0ss1 = Zero
w1ss1 = Zero
w0ss2 = Zero
w1ss2 = Zero
w0ss3 = Zero
w1ss3 = Zero
w0ss4 = Zero
w1ss4 = Zero
w0ss5 = Zero
w1ss5 = Zero
w0ss6 = Zero
w1ss6 = Zero
w0ss7 = Zero
w1ss7 = Zero
w0ss8 = Zero
w1ss8 = Zero
w0ss9 = Zero
w1ss9 = Zero
w0ss10 = Zero
w1ss10 = Zero
w0ss11 = Zero
w1ss11 = Zero
w0ss12 = Zero
w1ss12 = Zero
w0ss13 = Zero
w1ss13 = Zero
w0ss14 = Zero
w1ss14 = Zero
w0ss15 = Zero
w1ss15 = Zero
w0ss16 = Zero
w1ss16 = Zero
w0ss18 = Zero
w1ss18 = Zero

! ss(1-1)  ar(01)-bl(32)-
! ss(1-2)  ar(02)-bl(31)-
! ss(1-3)  ar(13)-bl(20)-
! ss(1-4)  ar(23)-bl(10)-
! ss(1-5)  (22)-ar(13)-bl(31)-
! ss(1-6)  (11)-ar(23)-bl(32)-
! ss(1-7)  ar(13)-c'(21)-bl(32)-
! ss(1-8)  ar(13)-c'(22)-bl(31)-
! ss(1-9)  ar(23)-c'(11)-bl(32)-
! ss(1-10) ar(23)-c'(12)-bl(31)-
! ss(1-11) ar(13)-bl(31)-c"(22)-
! ss(1-12) ar(13)-bl(32)-c"(21)-
! ss(1-13) ar(23)-bl(31)-c"(12)-
! ss(1-14) ar(23)-bl(32)-c"(11)-
! ss(1-15) (22)-drl(11)-
! ss(1-16) (11)-drl(22)-
! ss(1-17) drl(22)-c"(11)-
! ss(1-18) drl(11)-c"(22)-
! ss(1-19) drl(12)-c"(21)-
! ss(1-20) drl(33)-c"(00)-
! ss(1-20) drl(33)-c"(11)-c"(22)-
! ss(1-20) (11)drl(33)-c"(22)-
! ss(1-20) (11)(22)drl(33)-
! ss(1-20) drl(33)-c"(22)-c"(11)-
! ss(1-20) (22)drl(33)-c"(11)-
! ss(1-20) (22)(11)drl(33)-
! ss(1-20) (21)(12)drl(33)-
do lri=norb_frz+1,norb_dz-1
  lmi = lsm_inn(lri)
  do lrj=lri+1,norb_dz
    lmj = lsm_inn(lrj)
    lmij = Mul(lmi,lmj)
    jmlr = Mul(jml,jmr)
    if (lmij /= jmlr) cycle
    w0ss2 = w0_ss(2)
    w1ss2 = w1_ss(2)
    w0ss4 = w0_ss(4)
    w1ss4 = w1_ss(4)
    w0ss5 = w0_ss(5)
    w1ss5 = w1_ss(5)
    w0ss10 = -w0_ss(10)
    w1ss10 = -w1_ss(10)
    w0ss14 = w0_ss(14)
    w1ss14 = w1_ss(14)
    if (jb_sys > 0) then
      w0ss1 = w0_ss(1)
      w1ss1 = w1_ss(1)
      w0ss3 = w0_ss(3)
      w1ss3 = w1_ss(3)
      w0ss6 = w0_ss(6)
      w1ss6 = w1_ss(6)
      w0ss7 = w0_ss(7)
      w1ss7 = w1_ss(7)
      w0ss8 = w0_ss(8)
      w1ss8 = w1_ss(8)
      w0ss9 = w0_ss(9)
      w1ss9 = w1_ss(9)
      w0ss11 = w0_ss(11)
      w1ss11 = w1_ss(11)
      w0ss12 = w0_ss(12)
      w1ss12 = w1_ss(12)
      w0ss13 = w0_ss(13)
      w1ss13 = w1_ss(13)
    end if
    ni = mod(lrj-lri,2)
    if (ni == 0) then
      w0ss2 = -w0ss2
      w1ss2 = -w1ss2
      w0ss4 = -w0ss4
      w1ss4 = -w1ss4
      w0ss5 = -w0ss5
      w1ss5 = -w1ss5
      w0ss10 = -w0ss10
      w1ss10 = -w1ss10
      w0ss14 = -w0ss14
      w1ss14 = -w1ss14
      if (jb_sys > 0) then
        w0ss1 = -w0ss1
        w1ss1 = -w1ss1
        w0ss3 = -w0ss3
        w1ss3 = -w1ss3
        w0ss6 = -w0ss6
        w1ss6 = -w1ss6
        w0ss7 = -w0ss7
        w1ss7 = -w1ss7
        w0ss8 = -w0ss8
        w1ss8 = -w1ss8
        w0ss9 = -w0ss9
        w1ss9 = -w1ss9
        w0ss11 = -w0ss11
        w1ss11 = -w1ss11
        w0ss12 = -w0ss12
        w1ss12 = -w1ss12
        w0ss13 = -w0ss13
        w1ss13 = -w1ss13
      end if
    end if

    if ((jml == 1) .and. (lmij == jmr)) then
      iwdl = just(lri,lri)
      ! ss(1-1)   ar(01)-bl(32)-
      if (jb_sys > 0) then
        iwdr = just(lrj,lri)
        vlop0 = w0*w0ss1
        vlop1 = w1*w1ss1
        !lri,lrj,lra
        if (line == 26) call comp_loop(5,lri,lrj,lrs,lra,vlop0,vlop1,wl)
        !lri,lrj,lrs,lra
        if (line == 28) call comp_loop(7,lri,lrj,lrs,lra,vlop0,vlop1,wl)
        !lri,lrj,lrs,lra
        if (line == 29) call comp_loop(6,lri,lrj,lrs,lra,vlop0,vlop1,wl)
        call prodab(3,jpel,iwdl,iwdr,jwl,jwr,wl,jper)
      end if
      ! ss(1-2)  ar(02)-bl(31)-
      iwdr = just(lri,lrj)
      vlop0 = w0*w0ss2
      vlop1 = w1*w1ss2
      !lri,lrj,lra
      if (line == 26) call comp_loop(5,lri,lrj,lrs,lra,vlop0,vlop1,wl)
      !lri,lrj,lrs,lra
      if (line == 28) call comp_loop(7,lri,lrj,lrs,lra,vlop0,vlop1,wl)
      !lri,lrj,lrs,lra
      if (line == 29) call comp_loop(6,lri,lrj,lrs,lra,vlop0,vlop1,wl)
      call prodab(3,jpel,iwdl,iwdr,jwl,jwr,wl,jper)
    end if

    if ((jmr == 1) .and. (lmij == jml)) then
      iwdr = just(lrj,lrj)
      ! ss(1-3)  ar(13)-bl(20)-
      if (jb_sys > 0) then
        iwdl = just(lrj,lri)
        vlop0 = w0*w0ss3
        vlop1 = w1*w1ss3
        !lri,lrj,lra
        if (line == 26) call comp_loop(5,lri,lrj,lrs,lra,vlop0,vlop1,wl)
        !lri,lrj,lrs,lra
        if (line == 28) call comp_loop(7,lri,lrj,lrs,lra,vlop0,vlop1,wl)
        !lri,lrj,lrs,lra
        if (line == 29) call comp_loop(6,lri,lrj,lrs,lra,vlop0,vlop1,wl)
        call prodab(3,jpel,iwdl,iwdr,jwl,jwr,wl,jper)
      end if
      ! ss(1-4)  ar(23)-bl(10)-        act -c"-                  ! iprad
      iwdl = just(lri,lrj)
      vlop0 = w0*w0ss4
      vlop1 = w1*w1ss4
      !lri,lrj,lra
      if (line == 26) call comp_loop(5,lri,lrj,lrs,lra,vlop0,vlop1,wl)
      !lri,lrj,lrs,lra
      if (line == 28) call comp_loop(7,lri,lrj,lrs,lra,vlop0,vlop1,wl)
      !lri,lrj,lrs,lra
      if (line == 29) call comp_loop(6,lri,lrj,lrs,lra,vlop0,vlop1,wl)
      call prodab(3,jpel,iwdl,iwdr,jwl,jwr,wl,jper)
    end if

    vlop0 = w0*w0ss5
    vlop1 = w1*w1ss5
    !lri,lrj,lra
    if (line == 26) call comp_loop(5,lri,lrj,lrs,lra,vlop0,vlop1,wl)
    !lri,lrj,lrs,lra
    if (line == 28) call comp_loop(7,lri,lrj,lrs,lra,vlop0,vlop1,wl)
    !lri,lrj,lrs,lra
    if (line == 29) call comp_loop(6,lri,lrj,lrs,lra,vlop0,vlop1,wl)
    if (jb_sys > 0) then
      vlop0 = w0*w0ss6
      vlop1 = w1*w1ss6
      !lri,lrj,lra
      if (line == 26) call comp_loop(5,lri,lrj,lrs,lra,vlop0,vlop1,wl1)
      !lri,lrj,lrs,lra
      if (line == 28) call comp_loop(7,lri,lrj,lrs,lra,vlop0,vlop1,wl1)
      !lri,lrj,lrs,lra
      if (line == 29) call comp_loop(6,lri,lrj,lrs,lra,vlop0,vlop1,wl1)
    end if
    do lrk=norb_frz+1,lri-1
      lmk = lsm_inn(lrk)
      lmki = Mul(lmk,lmi)
      lmkj = Mul(lmk,lmj)
      if ((lmki == jml) .and. (lmkj == jmr)) then
        ! ss(1-5)  (22)-ar(13)-bl(31)-
        iwdl = just(lrk,lri)
        iwdr = just(lrk,lrj)
        call prodab(3,jpel,iwdl,iwdr,jwl,jwr,wl,jper)
        if (jb_sys > 0) then
          ! ss(1-6)  (11)-ar(23)-bl(32)-
          iwdl = just(lri,lrk)
          iwdr = just(lrj,lrk)
          call prodab(3,jpel,iwdl,iwdr,jwl,jwr,wl1,jper)
        end if
      end if
    end do

    if (jb_sys > 0) then
      vlop0 = w0*w0ss7
      vlop1 = w1*w1ss7
      !lri,lrj,lra
      if (line == 26) call comp_loop(5,lri,lrj,lrs,lra,vlop0,vlop1,wl1)
      !lri,lrj,lrs,lra
      if (line == 28) call comp_loop(7,lri,lrj,lrs,lra,vlop0,vlop1,wl1)
      !lri,lrj,lrs,lra
      if (line == 29) call comp_loop(6,lri,lrj,lrs,lra,vlop0,vlop1,wl1)
      vlop0 = w0*w0ss8
      vlop1 = w1*w1ss8
      !lri,lrj,lra
      if (line == 26) call comp_loop(5,lri,lrj,lrs,lra,vlop0,vlop1,wl2)
      !lri,lrj,lrs,lra
      if (line == 28) call comp_loop(7,lri,lrj,lrs,lra,vlop0,vlop1,wl2)
      !lri,lrj,lrs,lra
      if (line == 29) call comp_loop(6,lri,lrj,lrs,lra,vlop0,vlop1,wl2)
      vlop0 = w0*w0ss9
      vlop1 = w1*w1ss9
      !lri,lrj,lra
      if (line == 26) call comp_loop(5,lri,lrj,lrs,lra,vlop0,vlop1,wl3)
      !lri,lrj,lrs,lra
      if (line == 28) call comp_loop(7,lri,lrj,lrs,lra,vlop0,vlop1,wl3)
      !lri,lrj,lrs,lra
      if (line == 29) call comp_loop(6,lri,lrj,lrs,lra,vlop0,vlop1,wl3)
    end if
    vlop0 = w0*w0ss10
    vlop1 = w1*w1ss10
    !lri,lrj,lra
    if (line == 26) call comp_loop(5,lri,lrj,lrs,lra,vlop0,vlop1,wl4)
    !lri,lrj,lrs,lra
    if (line == 28) call comp_loop(7,lri,lrj,lrs,lra,vlop0,vlop1,wl4)
    !lri,lrj,lrs,lra
    if (line == 29) call comp_loop(6,lri,lrj,lrs,lra,vlop0,vlop1,wl4)

    do lrk=lri+1,lrj-1
      lmk = lsm_inn(lrk)
      lmki = Mul(lmk,lmi)
      lmkj = Mul(lmk,lmj)
      if ((lmki == jml) .and. (lmkj == jmr)) then
        if (jb_sys > 0) then
          ! ss(1-7)  ar(13)-c'(21)-bl(32)-
          iwdl = just(lrk,lri)
          iwdr = just(lrj,lrk)
          call prodab(3,jpel,iwdl,iwdr,jwl,jwr,-wl1,jper)
          ! ss(1-8)  ar(13)-c'(22)-bl(31)-
          iwdl = just(lrk,lri)
          iwdr = just(lrk,lrj)
          call prodab(3,jpel,iwdl,iwdr,jwl,jwr,-wl2,jper)
          ! ss(1-9)  ar(23)-c'(11)-bl(32)-
          iwdl = just(lri,lrk)
          iwdr = just(lrj,lrk)
          !wl = (vlop0-vlop1)*vint_ci(list)-2*vlop0*vint_ci(list+1)
          call prodab(3,jpel,iwdl,iwdr,jwl,jwr,-wl3,jper)
        end if
        ! ss(1-10) ar(23)-c'(12)-bl(31)-
        iwdl = just(lri,lrk)
        iwdr = just(lrk,lrj)
        call prodab(3,jpel,iwdl,iwdr,jwl,jwr,wl4,jper)
      end if
    end do

    if (jb_sys > 0) then
      vlop0 = w0*w0ss11
      vlop1 = w1*w1ss11
      !lri,lrj,lra
      if (line == 26) call comp_loop(5,lri,lrj,lrs,lra,vlop0,vlop1,wl1)
      !lri,lrj,lrs,lra
      if (line == 28) call comp_loop(7,lri,lrj,lrs,lra,vlop0,vlop1,wl1)
      !lri,lrj,lrs,lra
      if (line == 29) call comp_loop(6,lri,lrj,lrs,lra,vlop0,vlop1,wl1)
      vlop0 = w0*w0ss12
      vlop1 = w1*w1ss12
      !lri,lrj,lra
      if (line == 26) call comp_loop(5,lri,lrj,lrs,lra,vlop0,vlop1,wl2)
      !lri,lrj,lrs,lra
      if (line == 28) call comp_loop(7,lri,lrj,lrs,lra,vlop0,vlop1,wl2)
      !lri,lrj,lrs,lra
      if (line == 29) call comp_loop(6,lri,lrj,lrs,lra,vlop0,vlop1,wl2)
      vlop0 = w0*w0ss13
      vlop1 = w1*w1ss13
      !lri,lrj,lra
      if (line == 26) call comp_loop(5,lri,lrj,lrs,lra,vlop0,vlop1,wl3)
      !lri,lrj,lrs,lra
      if (line == 28) call comp_loop(7,lri,lrj,lrs,lra,vlop0,vlop1,wl3)
      !lri,lrj,lrs,lra
      if (line == 29) call comp_loop(6,lri,lrj,lrs,lra,vlop0,vlop1,wl3)
    end if
    vlop0 = w0*w0ss14
    vlop1 = w1*w1ss14
    !lri,lrj,lra
    if (line == 26) call comp_loop(5,lri,lrj,lrs,lra,vlop0,vlop1,wl4)
    !lri,lrj,lrs,lra
    if (line == 28) call comp_loop(7,lri,lrj,lrs,lra,vlop0,vlop1,wl4)
    !lri,lrj,lrs,lra
    if (line == 29) call comp_loop(6,lri,lrj,lrs,lra,vlop0,vlop1,wl4)

    do lrk=lrj+1,norb_dz
      lmk = lsm_inn(lrk)
      lmki = Mul(lmk,lmi)
      lmkj = Mul(lmk,lmj)
      if ((lmki == jml) .and. (lmkj == jmr)) then
        if (jb_sys > 0) then
          ! ss(1-11) ar(13)-bl(31)-c"(22)-
          iwdl = just(lrk,lri)
          iwdr = just(lrk,lrj)
          call prodab(3,jpel,iwdl,iwdr,jwl,jwr,wl1,jper)
          ! ss(1-12) ar(13)-bl(32)-c"(21)-
          iwdl = just(lrk,lri)
          iwdr = just(lrj,lrk)
          call prodab(3,jpel,iwdl,iwdr,jwl,jwr,wl2,jper)
          ! ss(1-13) ar(23)-bl(31)-c"(12)-
          iwdl = just(lri,lrk)
          iwdr = just(lrk,lrj)
          call prodab(3,jpel,iwdl,iwdr,jwl,jwr,wl3,jper)
        end if
        ! ss(1-14) ar(23)-bl(32)-c"(11)- act -c"-
        iwdl = just(lri,lrk)
        iwdr = just(lrj,lrk)
        call prodab(3,jpel,iwdl,iwdr,jwl,jwr,wl4,jper)
      end if
    end do
  end do
end do

if (jpad /= jpadl) return

!if ((jb_sys > 0) .or. (jwl >= jwr)) then
if (jb_sys > 0) then
  if ((jpad > 17) .and. (jpad < 25)) then
    do lri=norb_frz+1,norb_dz
      lmi = lsm_inn(lri)
      do lrj=lri+1,norb_dz
        lmj = lsm_inn(lrj)
        lmij = Mul(lmi,lmj)
        if ((lmij /= jml) .or. (jml /= jmr)) cycle
        iwdl = just(lrj,lri)
        iwdr = just(lri,lrj)
        ! ss(1-19) drl(12)-c"(21)-
        vlop0 = w0*w0_ss(19)
        vlop1 = w1*w1_ss(19)
        !lri,lra
        if (line == 26) call comp_loop(9,lri,0,0,lra,vlop0,vlop1,wl)
        !lri,lrs,lra
        if (line == 28) call comp_loop(12,lri,0,lrs,lra,vlop0,vlop1,wl)
        !lri,lrs,lra
        if (line == 29) call comp_loop(11,lri,0,lrs,lra,vlop0,vlop1,wl)
        !wl = (vlop0-vlop1)*voint(lri,lrb)
        call prodab(3,jpel,iwdl,iwdr,jwl,jwr,wl,jper)
      end do
    end do
  end if
end if
if (jwl >= jwr) return

w0ss15 = w0_ss(15)
w1ss15 = w1_ss(15)
w0ss17 = w0_ss(17)
w1ss17 = w1_ss(17)
w0ss20 = w0_ss(20)
if (jb_sys > 0) then
  w0ss16 = w0_ss(16)
  w1ss16 = w1_ss(16)
  w0ss18 = w0_ss(18)
  w1ss18 = w1_ss(18)
end if

if ((jml == 1) .and. (jmr == 1)) then
  ! ss(1-20) drl(33)-c"(00)-                          ! ipl(r)ad=1 or =ns
  do lr0=norb_frz+1,norb_dz
    iwdl = just(lr0,lr0)
    iwdr = iwdl
    vlop0 = w0*w0_ss(20)
    vlop1 = Zero
    wl = Zero
    do lrk=1,norb_dz
      if (lrk == lr0) cycle
      !lrk,lra
      if (line == 26) call comp_loop(9,lrk,0,0,lra,vlop0,vlop1,wl1)
      !lrk,lrs,lra    lrs,lra,lrk
      !if (line == 28) call comp_loop(12,lrk,lrs,lra,lra,vlop0,vlop1,wl1)
      if (line == 28) call comp_loop(12,lrk,0,lrs,lra,vlop0,vlop1,wl1)
      !lrk,lrs,lra
      if (line == 29) call comp_loop(11,lrk,0,lrs,lra,vlop0,vlop1,wl1)
      !if (line == 29) call comp_loop(11,lrk,lrs,lra,lra,vlop0,vlop1,wl1)
      wl = wl+wl1
    end do
    call prodab(3,jpel,iwdl,iwdr,jwl,jwr,wl,jper)
  end do
end if
do lri=norb_frz+1,norb_dz
  lmi = lsm_inn(lri)
  do lrj=lri+1,norb_dz
    lmj = lsm_inn(lrj)
    lmij = Mul(lmi,lmj)
    if ((lmij /= jml) .or. (jml /= jmr)) cycle
    if ((jwl >= jwr) .and. (jb_sys == 0)) cycle
    wl = Zero
    iwdl = just(lri,lrj)
    iwdr = iwdl
    ! ss(1-15) (22)-drl(11)-
    vlop0 = w0*w0ss15
    vlop1 = w1*w1ss15
    wl = Zero
    !lrj,lra
    if (line == 26) call comp_loop(9,lrj,0,0,lra,vlop0,vlop1,wl1)
    !lrj,lrs,lra
    if (line == 28) call comp_loop(12,lrj,0,lrs,lra,vlop0,vlop1,wl1)
    !lrj,lrs,lra
    if (line == 29) call comp_loop(11,lrj,0,lrs,lra,vlop0,vlop1,wl1)
    wl = wl+wl1
    !wl = wl+(vlop0-vlop1)*voint(lrj,lrb)
    ! ss(1-17) drl(22)-c"(11)-
    vlop0 = w0*w0ss17
    vlop1 = w1*w1ss17
    !lri,lra
    if (line == 26) call comp_loop(9,lri,0,0,lra,vlop0,vlop1,wl1)
    !lri,lrs,lra
    if (line == 28) call comp_loop(12,lri,0,lrs,lra,vlop0,vlop1,wl1)
    !lri,lrs,lra
    if (line == 29) call comp_loop(11,lri,0,lrs,lra,vlop0,vlop1,wl1)
    wl = wl+wl1
    !wl = wl+(vlop0-vlop1)*voint(lri,lrb)
    ! ss(1-20) (22)(11)drl(33)-
    ! ss(1-20) (22)drl(33)-c"(11)-
    ! ss(1-20) drl(33)-c"(22)-c"(11)-
    vlop0 = w0*w0ss20
    vlop1 = Zero
    do lrk=1,norb_dz
      if (lrk == lri) cycle
      if (lrk == lrj) cycle
      !lrk,lra
      if (line == 26) call comp_loop(9,lrk,0,0,lra,vlop0,vlop1,wl1)
      !lrk,lrs,lra
      if (line == 28) call comp_loop(12,lrk,0,lrs,lra,vlop0,vlop1,wl1)
      !lrk,lrs,lra
      if (line == 29) call comp_loop(11,lrk,0,lrs,lra,vlop0,vlop1,wl1)
      wl = wl+wl1
      !wl = wl+vlop0*voint(lrk,lrb)
    end do
    call prodab(3,jpel,iwdl,iwdr,jwl,jwr,wl,jper)
    if (jb_sys > 0) then
      iwdl = just(lrj,lri)
      iwdr = iwdl
      !ss(1-16) (11)-drl(22)-
      vlop0 = w0*w0ss16
      vlop1 = w1*w1ss16
      wl = Zero
      !lrj,lra
      if (line == 26) call comp_loop(9,lrj,0,0,lra,vlop0,vlop1,wl1)
      !lrj,lrs,lra
      if (line == 28) call comp_loop(12,lrj,0,lrs,lra,vlop0,vlop1,wl1)
      !lrj,lrs,lra
      if (line == 29) call comp_loop(11,lrj,0,lrs,lra,vlop0,vlop1,wl1)
      wl = wl+wl1
      !wl = (vlop0-vlop1)*voint(lrj,lrb)
      ! ss(1-18) drl(11)-c"(22)-
      vlop0 = w0*w0ss18
      vlop1 = w1*w1ss18
      !lri,lra
      if (line == 26) call comp_loop(9,lri,0,0,lra,vlop0,vlop1,wl1)
      !lri,lrs,lra
      if (line == 28) call comp_loop(12,lri,0,lrs,lra,vlop0,vlop1,wl1)
      !lri,lrs,lra
      if (line == 29) call comp_loop(11,lri,0,lrs,lra,vlop0,vlop1,wl1)
      wl = wl+wl1
      !wl = wl+(vlop0-vlop1)*voint(lri,lrb)
      ! ss(1-20) drl(33)-c"(11)-c"(22)-
      ! ss(1-20) (11)drl(33)-c"(22)-
      ! ss(1-20) (11)(22)drl(33)-
      vlop0 = w0*w0ss20
      vlop1 = Zero
      do lrk=1,norb_dz
        if (lrk == lri) cycle
        if (lrk == lrj) cycle
        !lrk,lra
        if (line == 26) call comp_loop(9,lrk,0,0,lra,vlop0,vlop1,wl1)
        !lrk,lrs,lra
        if (line == 28) call comp_loop(12,lrk,0,lrs,lra,vlop0,vlop1,wl1)
        !lrk,lrs,lra
        if (line == 29) call comp_loop(11,lrk,0,lrs,lra,vlop0,vlop1,wl1)
        wl = wl+wl1
        !wl = wl+vlop0*voint(lrk,lrb)
      end do
      call prodab(3,jpel,iwdl,iwdr,jwl,jwr,wl,jper)
    end if
  end do
end do

end subroutine ss_head_dbl_tail_act
