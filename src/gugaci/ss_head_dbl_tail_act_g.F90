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

subroutine SS_HEAD_DBL_TAIL_ACT_G(LRA)

use gugaci_global, only: jb_sys, jml, jmr, jpad, jpadl, jpel, jper, just, jwl, jwr, line, lrs, lsm_inn, norb_dz, norb_frz, w0, &
                         w0_ss, w1, w1_ss
use Symmetry_Info, only: Mul
use Constants, only: Zero
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: lra
integer(kind=iwp) :: iwdl, iwdr, jmlr, list0, list0_1, list0_2, list0_3, list0_4, list1, list1_1, list1_2, list1_3, list1_4, lmi, &
                     lmij, lmj, lmk, lmki, lmkj, lr0, lri, lrj, lrk, ni
real(kind=wp) :: vlop0, vlop1, w0ss1, w0ss10, w0ss11, w0ss12, w0ss13, w0ss14, w0ss15, w0ss16, w0ss17, w0ss18, w0ss2, w0ss20, &
                 w0ss3, w0ss4, w0ss5, w0ss6, w0ss7, w0ss8, w0ss9, w1ss1, w1ss10, w1ss11, w1ss12, w1ss13, w1ss14, w1ss15, w1ss16, &
                 w1ss17, w1ss18, w1ss2, w1ss3, w1ss4, w1ss5, w1ss6, w1ss7, w1ss8, w1ss9, wl0, wl0_1, wl0_2, wl0_3, wl0_4, wl1, &
                 wl1_1, wl1_2, wl1_3, wl1_4, xwl1_1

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

! SS(1-1)  Ar(01)-Bl(32)-
! SS(1-2)  Ar(02)-Bl(31)-
! SS(1-3)  Ar(13)-Bl(20)-
! SS(1-4)  Ar(23)-Bl(10)-
! SS(1-5)  (22)-Ar(13)-Bl(31)-
! SS(1-6)  (11)-Ar(23)-Bl(32)-
! SS(1-7)  Ar(13)-C'(21)-Bl(32)-
! SS(1-8)  Ar(13)-C'(22)-Bl(31)-
! SS(1-9)  Ar(23)-C'(11)-Bl(32)-
! SS(1-10) Ar(23)-C'(12)-Bl(31)-
! SS(1-11) Ar(13)-Bl(31)-C"(22)-
! SS(1-12) Ar(13)-Bl(32)-C"(21)-
! SS(1-13) Ar(23)-Bl(31)-C"(12)-
! SS(1-14) Ar(23)-Bl(32)-C"(11)-
! SS(1-15) (22)-Drl(11)-
! SS(1-16) (11)-Drl(22)-
! SS(1-17) Drl(22)-C"(11)-
! SS(1-18) Drl(11)-C"(22)-
! SS(1-19) Drl(12)-C"(21)-
! SS(1-20) Drl(33)-C"(00)-
! SS(1-20) Drl(33)-C"(11)-C"(22)-
! SS(1-20) (11)Drl(33)-C"(22)-
! SS(1-20) (11)(22)Drl(33)-
! SS(1-20) Drl(33)-C"(22)-C"(11)-
! SS(1-20) (22)Drl(33)-C"(11)-
! SS(1-20) (22)(11)Drl(33)-
! ss(1-20) (21)(12)Drl(33)-

do LRI=NORB_FRZ+1,NORB_DZ-1
  LMI = LSM_INN(LRI)
  do LRJ=LRI+1,NORB_DZ
    LMJ = LSM_INN(LRJ)
    LMIJ = Mul(LMI,LMJ)
    JMLR = Mul(JML,JMR)
    if (LMIJ /= JMLR) cycle
    W0SS2 = W0_SS(2)
    W1SS2 = W1_SS(2)
    W0SS4 = W0_SS(4)
    W1SS4 = W1_SS(4)
    W0SS5 = W0_SS(5)
    W1SS5 = W1_SS(5)
    W0SS10 = -W0_SS(10)
    W1SS10 = -W1_SS(10)
    W0SS14 = W0_SS(14)
    W1SS14 = W1_SS(14)
    if (JB_SYS > 0) then
      W0SS1 = W0_SS(1)
      W1SS1 = W1_SS(1)
      W0SS3 = W0_SS(3)
      W1SS3 = W1_SS(3)
      W0SS6 = W0_SS(6)
      W1SS6 = W1_SS(6)
      W0SS7 = W0_SS(7)
      W1SS7 = W1_SS(7)
      W0SS8 = W0_SS(8)
      W1SS8 = W1_SS(8)
      W0SS9 = W0_SS(9)
      W1SS9 = W1_SS(9)
      W0SS11 = W0_SS(11)
      W1SS11 = W1_SS(11)
      W0SS12 = W0_SS(12)
      W1SS12 = W1_SS(12)
      W0SS13 = W0_SS(13)
      W1SS13 = W1_SS(13)
    end if
    NI = mod(LRJ-LRI,2)
    if (NI == 0) then
      W0SS2 = -W0SS2
      W1SS2 = -W1SS2
      W0SS4 = -W0SS4
      W1SS4 = -W1SS4
      W0SS5 = -W0SS5
      W1SS5 = -W1SS5
      W0SS10 = -W0SS10
      W1SS10 = -W1SS10
      W0SS14 = -W0SS14
      W1SS14 = -W1SS14
      if (JB_SYS > 0) then
        W0SS1 = -W0SS1
        W1SS1 = -W1SS1
        W0SS3 = -W0SS3
        W1SS3 = -W1SS3
        W0SS6 = -W0SS6
        W1SS6 = -W1SS6
        W0SS7 = -W0SS7
        W1SS7 = -W1SS7
        W0SS8 = -W0SS8
        W1SS8 = -W1SS8
        W0SS9 = -W0SS9
        W1SS9 = -W1SS9
        W0SS11 = -W0SS11
        W1SS11 = -W1SS11
        W0SS12 = -W0SS12
        W1SS12 = -W1SS12
        W0SS13 = -W0SS13
        W1SS13 = -W1SS13
      end if
    end if

    if ((JML == 1) .and. (LMIJ == JMR)) then
      IWDL = JUST(LRI,LRI)
      ! SS(1-1)   Ar(01)-Bl(32)-
      if (JB_SYS > 0) then
        IWDR = JUST(LRJ,LRI)
        VLOP0 = W0*W0SS1
        VLOP1 = W1*W1SS1
        !LRI,LRJ,LRA
        if (LINE == 26) call COMP_LOOP_G(5,LRI,LRJ,LRS,LRA,VLOP0,VLOP1,WL0,LIST0,WL1,LIST1)
        !LRI,LRJ,LRS,LRA
        if (LINE == 28) call COMP_LOOP_G(7,LRI,LRJ,LRS,LRA,VLOP0,VLOP1,WL0,LIST0,WL1,LIST1)
        !LRI,LRJ,LRS,LRA
        if (LINE == 29) call COMP_LOOP_G(6,LRI,LRJ,LRS,LRA,VLOP0,VLOP1,WL0,LIST0,WL1,LIST1)

        call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,WL0,JPER,LIST0)
        if (LIST1 /= 0) call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,WL1,JPER,LIST1)

      end if
      ! SS(1-2)  Ar(02)-Bl(31)-
      IWDR = JUST(LRI,LRJ)
      VLOP0 = W0*W0SS2
      VLOP1 = W1*W1SS2
      !LRI,LRJ,LRA
      if (LINE == 26) call COMP_LOOP_G(5,LRI,LRJ,LRS,LRA,VLOP0,VLOP1,WL0,LIST0,WL1,LIST1)
      !LRI,LRJ,LRS,LRA
      if (LINE == 28) call COMP_LOOP_G(7,LRI,LRJ,LRS,LRA,VLOP0,VLOP1,WL0,LIST0,WL1,LIST1)
      !LRI,LRJ,LRS,LRA
      if (LINE == 29) call COMP_LOOP_G(6,LRI,LRJ,LRS,LRA,VLOP0,VLOP1,WL0,LIST0,WL1,LIST1)
      call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,WL0,JPER,LIST0)
      if (LIST1 /= 0) call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,WL1,JPER,LIST1)

    end if

    if ((JMR == 1) .and. (LMIJ == JML)) then
      IWDR = JUST(LRJ,LRJ)
      ! SS(1-3)  Ar(13)-Bl(20)-
      if (JB_SYS > 0) then
        IWDL = JUST(LRJ,LRI)
        VLOP0 = W0*W0SS3
        VLOP1 = W1*W1SS3
        !LRI,LRJ,LRA
        if (LINE == 26) call COMP_LOOP_G(5,LRI,LRJ,LRS,LRA,VLOP0,VLOP1,WL0,LIST0,WL1,LIST1)
        !LRI,LRJ,LRS,LRA
        if (LINE == 28) call COMP_LOOP_G(7,LRI,LRJ,LRS,LRA,VLOP0,VLOP1,WL0,LIST0,WL1,LIST1)
        !LRI,LRJ,LRS,LRA
        if (LINE == 29) call COMP_LOOP_G(6,LRI,LRJ,LRS,LRA,VLOP0,VLOP1,WL0,LIST0,WL1,LIST1)
        call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,WL0,JPER,LIST0)
        if (LIST1 /= 0) call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,WL1,JPER,LIST1)

      end if
      ! SS(1-4)  Ar(23)-Bl(10)-        ACT -C"-                  ! IPRAD
      IWDL = JUST(LRI,LRJ)
      VLOP0 = W0*W0SS4
      VLOP1 = W1*W1SS4
      !LRI,LRJ,LRA
      if (LINE == 26) call COMP_LOOP_G(5,LRI,LRJ,LRS,LRA,VLOP0,VLOP1,WL0,LIST0,WL1,LIST1)
      !LRI,LRJ,LRS,LRA
      if (LINE == 28) call COMP_LOOP_G(7,LRI,LRJ,LRS,LRA,VLOP0,VLOP1,WL0,LIST0,WL1,LIST1)
      !LRI,LRJ,LRS,LRA
      if (LINE == 29) call COMP_LOOP_G(6,LRI,LRJ,LRS,LRA,VLOP0,VLOP1,WL0,LIST0,WL1,LIST1)
      call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,WL0,JPER,LIST0)
      if (LIST1 /= 0) call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,WL1,JPER,LIST1)
    end if

    VLOP0 = W0*W0SS5
    VLOP1 = W1*W1SS5
    !LRI,LRJ,LRA
    if (LINE == 26) call COMP_LOOP_G(5,LRI,LRJ,LRS,LRA,VLOP0,VLOP1,WL0,LIST0,WL1,LIST1)
    !LRI,LRJ,LRS,LRA
    if (LINE == 28) call COMP_LOOP_G(7,LRI,LRJ,LRS,LRA,VLOP0,VLOP1,WL0,LIST0,WL1,LIST1)
    !LRI,LRJ,LRS,LRA
    if (LINE == 29) call COMP_LOOP_G(6,LRI,LRJ,LRS,LRA,VLOP0,VLOP1,WL0,LIST0,WL1,LIST1)
    if (JB_SYS > 0) then
      VLOP0 = W0*W0SS6
      VLOP1 = W1*W1SS6
      !LRI,LRJ,LRA
      if (LINE == 26) call COMP_LOOP_G(5,LRI,LRJ,LRS,LRA,VLOP0,VLOP1,WL0_1,LIST0_1,WL1_1,LIST1_1)
      !LRI,LRJ,LRS,LRA
      if (LINE == 28) call COMP_LOOP_G(7,LRI,LRJ,LRS,LRA,VLOP0,VLOP1,WL0_1,LIST0_1,WL1_1,LIST1_1)
      !LRI,LRJ,LRS,LRA
      if (LINE == 29) call COMP_LOOP_G(6,LRI,LRJ,LRS,LRA,VLOP0,VLOP1,WL0_1,LIST0_1,WL1_1,LIST1_1)
    end if
    do LRK=NORB_FRZ+1,LRI-1
      LMK = LSM_INN(LRK)
      LMKI = Mul(LMK,LMI)
      LMKJ = Mul(LMK,LMJ)
      if ((LMKI == JML) .and. (LMKJ == JMR)) then
        ! SS(1-5)  (22)-Ar(13)-Bl(31)-
        IWDL = JUST(LRK,LRI)
        IWDR = JUST(LRK,LRJ)
        call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,WL0,JPER,LIST0)
        if (LIST1 /= 0) call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,WL1,JPER,LIST1)

        if (JB_SYS > 0) then
          ! SS(1-6)  (11)-Ar(23)-Bl(32)-
          IWDL = JUST(LRI,LRK)
          IWDR = JUST(LRJ,LRK)
          call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,WL0_1,JPER,LIST0_1)
          if (LIST1_1 /= 0) call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,WL1_1,JPER,LIST1_1)

        end if
      end if
    end do

    if (JB_SYS > 0) then
      VLOP0 = W0*W0SS7
      VLOP1 = W1*W1SS7
      !LRI,LRJ,LRA
      if (LINE == 26) call COMP_LOOP_G(5,LRI,LRJ,LRS,LRA,VLOP0,VLOP1,WL0_1,LIST0_1,WL1_1,LIST1_1)
      !LRI,LRJ,LRS,LRA
      if (LINE == 28) call COMP_LOOP_G(7,LRI,LRJ,LRS,LRA,VLOP0,VLOP1,WL0_1,LIST0_1,WL1_1,LIST1_1)
      !LRI,LRJ,LRS,LRA
      if (LINE == 29) call COMP_LOOP_G(6,LRI,LRJ,LRS,LRA,VLOP0,VLOP1,WL0_1,LIST0_1,WL1_1,LIST1_1)
      VLOP0 = W0*W0SS8
      VLOP1 = W1*W1SS8
      !LRI,LRJ,LRA
      if (LINE == 26) call COMP_LOOP_G(5,LRI,LRJ,LRS,LRA,VLOP0,VLOP1,WL0_2,LIST0_2,WL1_2,LIST1_2)
      !LRI,LRJ,LRS,LRA
      if (LINE == 28) call COMP_LOOP_G(7,LRI,LRJ,LRS,LRA,VLOP0,VLOP1,WL0_2,LIST0_2,WL1_2,LIST1_2)
      !LRI,LRJ,LRS,LRA
      if (LINE == 29) call COMP_LOOP_G(6,LRI,LRJ,LRS,LRA,VLOP0,VLOP1,WL0_2,LIST0_2,WL1_2,LIST1_2)
      VLOP0 = W0*W0SS9
      VLOP1 = W1*W1SS9
      !LRI,LRJ,LRA
      if (LINE == 26) call COMP_LOOP_G(5,LRI,LRJ,LRS,LRA,VLOP0,VLOP1,WL0_3,LIST0_3,WL1_3,LIST1_3)
      !LRI,LRJ,LRS,LRA
      if (LINE == 28) call COMP_LOOP_G(7,LRI,LRJ,LRS,LRA,VLOP0,VLOP1,WL0_3,LIST0_3,WL1_3,LIST1_3)
      !LRI,LRJ,LRS,LRA
      if (LINE == 29) call COMP_LOOP_G(6,LRI,LRJ,LRS,LRA,VLOP0,VLOP1,WL0_3,LIST0_3,WL1_3,LIST1_3)
    end if
    VLOP0 = W0*W0SS10
    VLOP1 = W1*W1SS10
    !LRI,LRJ,LRA
    if (LINE == 26) call COMP_LOOP_G(5,LRI,LRJ,LRS,LRA,VLOP0,VLOP1,WL0_4,LIST0_4,WL1_4,LIST1_4)
    !LRI,LRJ,LRS,LRA
    if (LINE == 28) call COMP_LOOP_G(7,LRI,LRJ,LRS,LRA,VLOP0,VLOP1,WL0_4,LIST0_4,WL1_4,LIST1_4)
    !LRI,LRJ,LRS,LRA
    if (LINE == 29) call COMP_LOOP_G(6,LRI,LRJ,LRS,LRA,VLOP0,VLOP1,WL0_4,LIST0_4,WL1_4,LIST1_4)

    do LRK=LRI+1,LRJ-1
      LMK = LSM_INN(LRK)
      LMKI = Mul(LMK,LMI)
      LMKJ = Mul(LMK,LMJ)
      if ((LMKI == JML) .and. (LMKJ == JMR)) then
        if (JB_SYS > 0) then
          ! SS(1-7)  Ar(13)-C'(21)-Bl(32)-
          IWDL = JUST(LRK,LRI)
          IWDR = JUST(LRJ,LRK)
          !call PRODAB(3,JPEL,IWDL,IWDR,JWL,JWR,-WL1,JPER)
          call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,-WL0_1,JPER,LIST0_1)
          if (LIST1_1 /= 0) call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,-WL1_1,JPER,LIST1_1)

          ! SS(1-8)  Ar(13)-C'(22)-Bl(31)-
          IWDL = JUST(LRK,LRI)
          IWDR = JUST(LRK,LRJ)
          !call PRODAB(3,JPEL,IWDL,IWDR,JWL,JWR,-WL2,JPER)
          call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,-WL0_2,JPER,LIST0_2)
          if (LIST1_2 /= 0) call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,-WL1_2,JPER,LIST1_2)

          ! SS(1-9)  Ar(23)-C'(11)-Bl(32)-
          IWDL = JUST(LRI,LRK)
          IWDR = JUST(LRJ,LRK)
          !WL = (VLOP0-VLOP1)*vint_ci(LIST)-2*VLOP0*vint_ci(LIST+1)
          !call PRODAB(3,JPEL,IWDL,IWDR,JWL,JWR,-WL3,JPER)
          call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,-WL0_3,JPER,LIST0_3)
          if (LIST1_3 /= 0) call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,-WL1_3,JPER,LIST1_3)

        end if
        ! SS(1-10) Ar(23)-C'(12)-Bl(31)-
        IWDL = JUST(LRI,LRK)
        IWDR = JUST(LRK,LRJ)
        !call PRODAB(3,JPEL,IWDL,IWDR,JWL,JWR,WL4,JPER)
        call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,WL0_4,JPER,LIST0_4)
        if (LIST1_4 /= 0) call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,WL1_4,JPER,LIST1_4)

      end if
    end do

    if (JB_SYS > 0) then
      VLOP0 = W0*W0SS11
      VLOP1 = W1*W1SS11
      !LRI,LRJ,LRA
      if (LINE == 26) call COMP_LOOP_G(5,LRI,LRJ,LRS,LRA,VLOP0,VLOP1,WL0_1,LIST0_1,xWL1_1,LIST1_1)
      !LRI,LRJ,LRS,LRA
      if (LINE == 28) call COMP_LOOP_G(7,LRI,LRJ,LRS,LRA,VLOP0,VLOP1,WL0_1,LIST0_1,WL1_1,LIST1_1)
      !LRI,LRJ,LRS,LRA
      if (LINE == 29) call COMP_LOOP_G(6,LRI,LRJ,LRS,LRA,VLOP0,VLOP1,WL0_1,LIST0_1,WL1_1,LIST1_1)
      VLOP0 = W0*W0SS12
      VLOP1 = W1*W1SS12
      !LRI,LRJ,LRA
      if (LINE == 26) call COMP_LOOP_G(5,LRI,LRJ,LRS,LRA,VLOP0,VLOP1,WL0_2,LIST0_2,WL1_2,LIST1_2)
      !LRI,LRJ,LRS,LRA
      if (LINE == 28) call COMP_LOOP_G(7,LRI,LRJ,LRS,LRA,VLOP0,VLOP1,WL0_2,LIST0_2,WL1_2,LIST1_2)
      !LRI,LRJ,LRS,LRA
      if (LINE == 29) call COMP_LOOP_G(6,LRI,LRJ,LRS,LRA,VLOP0,VLOP1,WL0_2,LIST0_2,WL1_2,LIST1_2)
      VLOP0 = W0*W0SS13
      VLOP1 = W1*W1SS13
      !LRI,LRJ,LRA
      if (LINE == 26) call COMP_LOOP_G(5,LRI,LRJ,LRS,LRA,VLOP0,VLOP1,WL0_3,LIST0_3,WL1_3,LIST1_3)
      !LRI,LRJ,LRS,LRA
      if (LINE == 28) call COMP_LOOP_G(7,LRI,LRJ,LRS,LRA,VLOP0,VLOP1,WL0_3,LIST0_3,WL1_3,LIST1_3)
      !LRI,LRJ,LRS,LRA
      if (LINE == 29) call COMP_LOOP_G(6,LRI,LRJ,LRS,LRA,VLOP0,VLOP1,WL0_3,LIST0_3,WL1_3,LIST1_3)
    end if
    VLOP0 = W0*W0SS14
    VLOP1 = W1*W1SS14
    !LRI,LRJ,LRA
    if (LINE == 26) call COMP_LOOP_G(5,LRI,LRJ,LRS,LRA,VLOP0,VLOP1,WL0_4,LIST0_4,WL1_4,LIST1_4)
    !LRI,LRJ,LRS,LRA
    if (LINE == 28) call COMP_LOOP_G(7,LRI,LRJ,LRS,LRA,VLOP0,VLOP1,WL0_4,LIST0_4,WL1_4,LIST1_4)
    !LRI,LRJ,LRS,LRA
    if (LINE == 29) call COMP_LOOP_G(6,LRI,LRJ,LRS,LRA,VLOP0,VLOP1,WL0_4,LIST0_4,WL1_4,LIST1_4)

    do LRK=LRJ+1,NORB_DZ
      LMK = LSM_INN(LRK)
      LMKI = Mul(LMK,LMI)
      LMKJ = Mul(LMK,LMJ)
      if ((LMKI == JML) .and. (LMKJ == JMR)) then
        if (JB_SYS > 0) then
          ! SS(1-11) Ar(13)-Bl(31)-C"(22)-
          IWDL = JUST(LRK,LRI)
          IWDR = JUST(LRK,LRJ)
          !call PRODAB(3,JPEL,IWDL,IWDR,JWL,JWR,WL1,JPER)
          call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,WL0_1,JPER,LIST0_1)
          if (LIST1_1 /= 0) call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,WL1_1,JPER,LIST1_1)

          ! SS(1-12) Ar(13)-Bl(32)-C"(21)-
          IWDL = JUST(LRK,LRI)
          IWDR = JUST(LRJ,LRK)
          !call PRODAB(3,JPEL,IWDL,IWDR,JWL,JWR,WL2,JPER)
          call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,WL0_2,JPER,LIST0_2)
          if (LIST1_2 /= 0) call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,WL1_2,JPER,LIST1_2)

          ! SS(1-13) Ar(23)-Bl(31)-C"(12)-
          IWDL = JUST(LRI,LRK)
          IWDR = JUST(LRK,LRJ)
          !call PRODAB(3,JPEL,IWDL,IWDR,JWL,JWR,WL3,JPER)
          call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,WL0_3,JPER,LIST0_3)
          if (LIST1_3 /= 0) call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,WL1_3,JPER,LIST1_3)

        end if
        ! SS(1-14) Ar(23)-Bl(32)-C"(11)- ACT -C"-
        IWDL = JUST(LRI,LRK)
        IWDR = JUST(LRJ,LRK)
        !call PRODAB(3,JPEL,IWDL,IWDR,JWL,JWR,WL4,JPER)
        call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,WL0_4,JPER,LIST0_4)
        if (LIST1_4 /= 0) call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,WL1_4,JPER,LIST1_4)

      end if
    end do
  end do
end do

if (JPAD /= JPADL) return

!if ((JB_SYS > 0) .or. (JWL >= JWR)) then
if (JB_SYS > 0) then
  if ((JPAD > 17) .and. (JPAD < 25)) then
    do LRI=NORB_FRZ+1,NORB_DZ
      LMI = LSM_INN(LRI)
      do LRJ=LRI+1,NORB_DZ
        LMJ = LSM_INN(LRJ)
        LMIJ = Mul(LMI,LMJ)
        if ((LMIJ /= JML) .or. (JML /= JMR)) cycle
        IWDL = JUST(LRJ,LRI)
        IWDR = JUST(LRI,LRJ)
        ! SS(1-19) Drl(12)-C"(21)-
        VLOP0 = W0*W0_SS(19)
        VLOP1 = W1*W1_SS(19)
        !LRI,LRA
        if (LINE == 26) call COMP_LOOP_G(9,LRI,0,0,LRA,VLOP0,VLOP1,WL0,LIST0,WL1,LIST1)
        !LRI,LRS,LRA
        if (LINE == 28) call COMP_LOOP_G(12,LRI,0,LRS,LRA,VLOP0,VLOP1,WL0,LIST0,WL1,LIST1)
        !LRI,LRS,LRA
        if (LINE == 29) call COMP_LOOP_G(11,LRI,0,LRS,LRA,VLOP0,VLOP1,WL0,LIST0,WL1,LIST1)
        !WL = (VLOP0-VLOP1)*VOINT(LRI,LRB)
        !call PRODAB(3,JPEL,IWDL,IWDR,JWL,JWR,WL,JPER)
        call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,WL0,JPER,LIST0)
        if (LIST1 /= 0) call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,WL1,JPER,LIST1)

      end do
    end do
  end if
end if
if (JWL >= JWR) return

W0SS15 = W0_SS(15)
W1SS15 = W1_SS(15)
W0SS17 = W0_SS(17)
W1SS17 = W1_SS(17)
W0SS20 = W0_SS(20)
if (JB_SYS > 0) then
  W0SS16 = W0_SS(16)
  W1SS16 = W1_SS(16)
  W0SS18 = W0_SS(18)
  W1SS18 = W1_SS(18)
end if

if ((JML == 1) .and. (JMR == 1)) then
  ! SS(1-20) Drl(33)-C"(00)-                         ! IPL(R)AD=1 or =NS
  do LR0=NORB_FRZ+1,NORB_DZ
    IWDL = JUST(LR0,LR0)
    IWDR = IWDL
    VLOP0 = W0*W0_SS(20)
    VLOP1 = Zero
    !WL = Zero
    do LRK=1,NORB_DZ
      if (LRK == LR0) cycle
      !LRK,LRA
      if (LINE == 26) call COMP_LOOP_G(9,LRK,0,0,LRA,VLOP0,VLOP1,WL0_1,LIST0_1,WL1_1,LIST1_1)
      !LRK,LRS,LRA    LRS,LRA,LRK
      if (LINE == 28) call COMP_LOOP_G(12,LRK,0,LRS,LRA,VLOP0,VLOP1,WL0_1,LIST0_1,WL1_1,LIST1_1)
      !LRK,LRS,LRA
      if (LINE == 29) call COMP_LOOP_G(11,LRK,0,LRS,LRA,VLOP0,VLOP1,WL0_1,LIST0_1,WL1_1,LIST1_1)
      !WL = WL+WL1
      call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,WL0_1,JPER,LIST0_1)
      if (LIST1_1 /= 0) call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,WL1_1,JPER,LIST1_1)

    end do
    !call PRODAB(3,JPEL,IWDL,IWDR,JWL,JWR,WL,JPER)
  end do
end if
do LRI=NORB_FRZ+1,NORB_DZ
  LMI = LSM_INN(LRI)
  do LRJ=LRI+1,NORB_DZ
    LMJ = LSM_INN(LRJ)
    LMIJ = Mul(LMI,LMJ)
    if ((LMIJ /= JML) .or. (JML /= JMR)) cycle
    if ((JWL >= JWR) .and. (JB_SYS == 0)) cycle
    !WL = Zero
    IWDL = JUST(LRI,LRJ)
    IWDR = IWDL
    ! SS(1-15) (22)-Drl(11)-
    VLOP0 = W0*W0SS15
    VLOP1 = W1*W1SS15
    !WL = Zero
    !LRJ,LRA
    if (LINE == 26) call COMP_LOOP_G(9,LRJ,0,0,LRA,VLOP0,VLOP1,WL0_1,LIST0_1,WL1_1,LIST1_1)
    !LRJ,LRS,LRA
    if (LINE == 28) call COMP_LOOP_G(12,LRJ,0,LRS,LRA,VLOP0,VLOP1,WL0_1,LIST0_1,WL1_1,LIST1_1)
    !LRJ,LRS,LRA
    if (LINE == 29) call COMP_LOOP_G(11,LRJ,0,LRS,LRA,VLOP0,VLOP1,WL0_1,LIST0_1,WL1_1,LIST1_1)
    !WL = WL+WL1
    call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,WL0_1,JPER,LIST0_1)
    if (LIST1_1 /= 0) call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,WL1_1,JPER,LIST1_1)

    !WL = WL+(VLOP0-VLOP1)*VOINT(LRJ,LRB)
    ! SS(1-17) Drl(22)-C"(11)-
    VLOP0 = W0*W0SS17
    VLOP1 = W1*W1SS17
    !LRI,LRA
    if (LINE == 26) call COMP_LOOP_G(9,LRI,0,0,LRA,VLOP0,VLOP1,WL0_1,LIST0_1,WL1_1,LIST1_1)
    !LRI,LRS,LRA
    if (LINE == 28) call COMP_LOOP_G(12,LRI,0,LRS,LRA,VLOP0,VLOP1,WL0_1,LIST0_1,WL1_1,LIST1_1)
    !LRI,LRS,LRA
    if (LINE == 29) call COMP_LOOP_G(11,LRI,0,LRS,LRA,VLOP0,VLOP1,WL0_1,LIST0_1,WL1_1,LIST1_1)
    !WL = WL+WL1
    call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,WL0_1,JPER,LIST0_1)
    if (LIST1_1 /= 0) call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,WL1_1,JPER,LIST1_1)

    !WL = WL+(VLOP0-VLOP1)*VOINT(LRI,LRB)
    ! SS(1-20) (22)(11)Drl(33)-
    ! SS(1-20) (22)Drl(33)-C"(11)-
    ! SS(1-20) Drl(33)-C"(22)-C"(11)-
    VLOP0 = W0*W0SS20
    VLOP1 = Zero
    do LRK=1,NORB_DZ
      if (LRK == LRI) cycle
      if (LRK == LRJ) cycle
      !LRK,LRA
      if (LINE == 26) call COMP_LOOP_G(9,LRK,0,0,LRA,VLOP0,VLOP1,WL0_1,LIST0_1,WL1_1,LIST1_1)
      !LRK,LRS,LRA
      if (LINE == 28) call COMP_LOOP_G(12,LRK,0,LRS,LRA,VLOP0,VLOP1,WL0_1,LIST0_1,WL1_1,LIST1_1)
      !LRK,LRS,LRA
      if (LINE == 29) call COMP_LOOP_G(11,LRK,0,LRS,LRA,VLOP0,VLOP1,WL0_1,LIST0_1,WL1_1,LIST1_1)
      !WL = WL+WL1
      call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,WL0_1,JPER,LIST0_1)
      if (LIST1_1 /= 0) call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,WL1_1,JPER,LIST1_1)

      !WL = WL+VLOP0*VOINT(LRK,LRB)
    end do
    !call PRODAB(3,JPEL,IWDL,IWDR,JWL,JWR,WL,JPER)
    if (JB_SYS > 0) then
      IWDL = JUST(LRJ,LRI)
      IWDR = IWDL
      ! SS(1-16) (11)-Drl(22)-
      VLOP0 = W0*W0SS16
      VLOP1 = W1*W1SS16
      !WL = Zero
      !LRJ,LRA
      if (LINE == 26) call COMP_LOOP_G(9,LRJ,0,0,LRA,VLOP0,VLOP1,WL0_1,LIST0_1,WL1_1,LIST1_1)
      !LRJ,LRS,LRA
      if (LINE == 28) call COMP_LOOP_G(12,LRJ,0,LRS,LRA,VLOP0,VLOP1,WL0_1,LIST0_1,WL1_1,LIST1_1)
      !LRJ,LRS,LRA
      if (LINE == 29) call COMP_LOOP_G(11,LRJ,0,LRS,LRA,VLOP0,VLOP1,WL0_1,LIST0_1,WL1_1,LIST1_1)
      !WL = WL+WL1
      call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,WL0_1,JPER,LIST0_1)
      if (LIST1_1 /= 0) call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,WL1_1,JPER,LIST1_1)

      !WL = (VLOP0-VLOP1)*VOINT(LRJ,LRB)
      ! SS(1-18) Drl(11)-C"(22)-
      VLOP0 = W0*W0SS18
      VLOP1 = W1*W1SS18
      !LRI,LRA
      if (LINE == 26) call COMP_LOOP_G(9,LRI,0,0,LRA,VLOP0,VLOP1,WL0_1,LIST0_1,WL1_1,LIST1_1)
      !LRI,LRS,LRA
      if (LINE == 28) call COMP_LOOP_G(12,LRI,0,LRS,LRA,VLOP0,VLOP1,WL0_1,LIST0_1,WL1_1,LIST1_1)
      !LRI,LRS,LRA
      if (LINE == 29) call COMP_LOOP_G(11,LRI,0,LRS,LRA,VLOP0,VLOP1,WL0_1,LIST0_1,WL1_1,LIST1_1)
      !WL = WL+WL1
      call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,WL0_1,JPER,LIST0_1)
      if (LIST1_1 /= 0) call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,WL1_1,JPER,LIST1_1)

      !WL = WL+(VLOP0-VLOP1)*VOINT(LRI,LRB)
      ! SS(1-20) Drl(33)-C"(11)-C"(22)-
      ! SS(1-20) (11)Drl(33)-C"(22)-
      ! SS(1-20) (11)(22)Drl(33)-
      VLOP0 = W0*W0SS20
      VLOP1 = Zero
      do LRK=1,NORB_DZ
        if (LRK == LRI) cycle
        if (LRK == LRJ) cycle
        !LRK,LRA
        if (LINE == 26) call COMP_LOOP_G(9,LRK,0,0,LRA,VLOP0,VLOP1,WL0_1,LIST0_1,WL1_1,LIST1_1)
        !LRK,LRS,LRA
        if (LINE == 28) call COMP_LOOP_G(12,LRK,0,LRS,LRA,VLOP0,VLOP1,WL0_1,LIST0_1,WL1_1,LIST1_1)
        !LRK,LRS,LRA
        if (LINE == 29) call COMP_LOOP_G(11,LRK,0,LRS,LRA,VLOP0,VLOP1,WL0_1,LIST0_1,WL1_1,LIST1_1)
        !WL = WL+WL1
        call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,WL0_1,JPER,LIST0_1)
        if (LIST1_1 /= 0) call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,WL1_1,JPER,LIST1_1)

        !WL = WL+VLOP0*VOINT(LRK,LRB)
      end do
      !call PRODAB(3,JPEL,IWDL,IWDR,JWL,JWR,WL,JPER)
    end if
  end do
end do

end subroutine SS_HEAD_DBL_TAIL_ACT_G
