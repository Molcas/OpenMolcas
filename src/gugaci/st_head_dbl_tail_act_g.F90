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

subroutine ST_HEAD_DBL_TAIL_ACT_G(LRA)

use gugaci_global, only: jb_sys, jml, jmr, jpel, jper, just, jwl, jwr, line, lrs, lsm_inn, norb_dz, norb_frz, w1, w1_st
use Symmetry_Info, only: Mul
use Constants, only: Zero
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: lra
integer(kind=iwp) :: iwds, iwdt, jmlr, list0, list0_1, list1, list1_1, lmi, lmij, lmj, lmk, lri, lrj, lrk, ni
real(kind=wp) :: vlop0, vlop1, w1st1, w1st2, w1st3, w1st4, wl0, wl0_1, wl1, wl1_1

! ST(2-1) Ar(02)-Bl(32)-
! ST(2-2) (22)Ar(13)-Bl(32)-
! ST(2-4) Ar(23)-C'(12)-Bl(32)-
! ST(2-4) Ar(23)-Bl(32)-C'(12)-
! ST(2-5) (22)Drl(12)-
! ST(2-6) Drl(22)-C"(12)-
do LRI=NORB_FRZ+1,NORB_DZ
  LMI = LSM_INN(LRI)
  do LRJ=LRI+1,NORB_DZ
    LMJ = LSM_INN(LRJ)
    LMIJ = Mul(LMI,LMJ)
    LMIJ = Mul(LMIJ,1)
    if ((JML == JMR) .and. (LMIJ == JML)) then
      IWDS = JUST(LRI,LRJ)
      IWDT = IWDS
      ! ST(2-5) (22)Drl(12)-
      VLOP1 = W1*W1_ST(5)             !D2-5
      VLOP0 = Zero
      !LRJ,LRA
      if (LINE == 26) call COMP_LOOP_G(9,LRJ,0,0,LRA,VLOP0,VLOP1,WL0,LIST0,WL1,LIST1)
      !LRJ,LRS,LRA
      if (LINE == 28) call COMP_LOOP_G(12,LRJ,0,LRS,LRA,VLOP0,VLOP1,WL0,LIST0,WL1,LIST1)
      !LRJ,LRS,LRA
      if (LINE == 29) call COMP_LOOP_G(11,LRJ,0,LRS,LRA,VLOP0,VLOP1,WL0,LIST0,WL1,LIST1)
      !call PRODAB_1(3,JPEL,IWDS,IWDT,JWL,JWR,WL2,JPER,LIST2,LIST3)
      call PRODAB_2(3,JPEL,IWDS,IWDT,JWL,JWR,WL0,JPER,LIST0)
      if (LIST1 /= 0) call PRODAB_2(3,JPEL,IWDS,IWDT,JWL,JWR,WL1,JPER,LIST1)

      ! ST(2-6) Drl(22)-C"(12)-
      VLOP1 = W1*W1_ST(6)             !D2-6
      VLOP0 = Zero
      !LRI,LRA
      if (LINE == 26) call COMP_LOOP_G(9,LRI,0,0,LRA,VLOP0,VLOP1,WL0_1,LIST0_1,WL1_1,LIST1_1)
      !LRI,LRS,LRA
      if (LINE == 28) call COMP_LOOP_G(12,LRI,0,LRS,LRA,VLOP0,VLOP1,WL0_1,LIST0_1,WL1_1,LIST1_1)
      !LRI,LRS,LRA
      if (LINE == 29) call COMP_LOOP_G(11,LRI,0,LRS,LRA,VLOP0,VLOP1,WL0_1,LIST0_1,WL1_1,LIST1_1)

      !call PRODAB_1(3,JPEL,IWDS,IWDT,JWL,JWR,WL2_1,JPER,LIST2_1,LIST3_1)
      call PRODAB_2(3,JPEL,IWDS,IWDT,JWL,JWR,WL0_1,JPER,LIST0_1)
      if (LIST1_1 /= 0) call PRODAB_2(3,JPEL,IWDS,IWDT,JWL,JWR,WL1_1,JPER,LIST1_1)

      !WL = WL+WL1
      !LIST = LIST3(LRA,LRB,LRI)
      !WL = WL-VLOP1*vint_ci(LIST)    !4.3 Vlop0=0        !!!!!
      !call PRODAB(3,JPEL,IWDS,IWDT,JWL,JWR,WL,JPER)
      ! ST(2-7) Drl(12)-C"(22)-
      if (JB_SYS > 0) then
        IWDS = JUST(LRJ,LRI)
        IWDT = JUST(LRI,LRJ)
        VLOP1 = W1*W1_ST(7)
        VLOP0 = Zero             !D2-6
        !LIST = LIST3(LRA,LRB,LRI)
        !WL = WL-VLOP1*vint_ci(LIST)    !4.3 Vlop0=0        !!!!!
        !LRI,LRA
        if (LINE == 26) call COMP_LOOP_G(9,LRI,0,0,LRA,VLOP0,VLOP1,WL0,LIST0,WL1,LIST1)
        !LRI,LRS,LRA
        if (LINE == 28) call COMP_LOOP_G(12,LRI,0,LRS,LRA,VLOP0,VLOP1,WL0,LIST0,WL1,LIST1)
        !LRI,LRS,LRA
        if (LINE == 29) call COMP_LOOP_G(11,LRI,0,LRS,LRA,VLOP0,VLOP1,WL0,LIST0,WL1,LIST1)
        !call PRODAB_1(3,JPEL,IWDS,IWDT,JWL,JWR,WL2,JPER,LIST2,LIST3)
        call PRODAB_2(3,JPEL,IWDS,IWDT,JWL,JWR,WL0,JPER,LIST0)
        if (LIST1 /= 0) call PRODAB_2(3,JPEL,IWDS,IWDT,JWL,JWR,WL1,JPER,LIST1)

        !call PRODAB(3,JPEL,IWDS,IWDT,JWL,JWR,WL,JPER)
      end if
    end if

    JMLR = Mul(JML,JMR)
    if (LMIJ /= JMLR) cycle
    W1ST1 = W1_ST(1)
    W1ST2 = W1_ST(2)
    W1ST3 = W1_ST(3)
    W1ST4 = W1_ST(4)
    NI = mod(LRJ-LRI,2)
    if (NI == 0) then
      W1ST1 = -W1ST1
      W1ST2 = -W1ST2
      W1ST3 = -W1ST3
      W1ST4 = -W1ST4
    end if
    if (JML == 1) then
      ! ST(2-1) Ar(02)-Bl(32)-
      IWDS = JUST(LRI,LRI)
      IWDT = JUST(LRI,LRJ)
      VLOP1 = W1*W1ST1
      VLOP0 = Zero
      !LIST = LIST4(LRI,LRJ,LRA,LRB)
      !LRI,LRJ,LRA
      if (LINE == 26) call COMP_LOOP_G(5,LRI,LRJ,LRS,LRA,VLOP0,VLOP1,WL0,LIST0,WL1,LIST1)
      !LRI,LRJ,LRS,LRA
      if (LINE == 28) call COMP_LOOP_G(7,LRI,LRJ,LRS,LRA,VLOP0,VLOP1,WL0,LIST0,WL1,LIST1)
      !LRI,LRJ,LRS,LRA
      if (LINE == 29) call COMP_LOOP_G(6,LRI,LRJ,LRS,LRA,VLOP0,VLOP1,WL0,LIST0,WL1,LIST1)
      !WL = -VLOP1*vint_ci(LIST)    !1.1 VLOP0=0        !!!!!
      !call PRODAB(3,JPEL,IWDS,IWDT,JWL,JWR,WL,JPER)
      !call PRODAB_1(3,JPEL,IWDS,IWDT,JWL,JWR,WL2,JPER,LIST2,LIST3)
      call PRODAB_2(3,JPEL,IWDS,IWDT,JWL,JWR,WL0,JPER,LIST0)
      if (LIST1 /= 0) call PRODAB_2(3,JPEL,IWDS,IWDT,JWL,JWR,WL1,JPER,LIST1)

    end if

    ! ST(2-2) (22)Ar(13)-Bl(32)-
    VLOP1 = W1*W1ST2
    !WL = -VLOP1*vint_ci(LIST)    !1.1
    VLOP0 = Zero
    !LRI,LRJ,LRA
    if (LINE == 26) call COMP_LOOP_G(5,LRI,LRJ,LRS,LRA,VLOP0,VLOP1,WL0,LIST0,WL1,LIST1)
    !LRI,LRJ,LRS,LRA
    if (LINE == 28) call COMP_LOOP_G(7,LRI,LRJ,LRS,LRA,VLOP0,VLOP1,WL0,LIST0,WL1,LIST1)
    !LRI,LRJ,LRS,LRA
    if (LINE == 29) call COMP_LOOP_G(6,LRI,LRJ,LRS,LRA,VLOP0,VLOP1,WL0,LIST0,WL1,LIST1)
    do LRK=NORB_FRZ+1,LRI-1
      LMK = LSM_INN(LRK)
      if (Mul(LMK,LMI) /= JML) cycle
      if (Mul(LMK,LMJ) /= JMR) cycle
      IWDS = JUST(LRK,LRI)
      IWDT = JUST(LRK,LRJ)
      !call PRODAB(3,JPEL,IWDS,IWDT,JWL,JWR,WL,JPER)
      !call PRODAB_1(3,JPEL,IWDS,IWDT,JWL,JWR,WL2,JPER,LIST2,LIST3)
      call PRODAB_2(3,JPEL,IWDS,IWDT,JWL,JWR,WL0,JPER,LIST0)
      if (LIST1 /= 0) call PRODAB_2(3,JPEL,IWDS,IWDT,JWL,JWR,WL1,JPER,LIST1)
    end do
    ! ST(2-3) Ar(13)-Bl(32)-C'(22)-
    ! ST(2-4) Ar(23)-Bl(32)-C'(12)-
    VLOP1 = W1*W1ST4
    VLOP0 = Zero
    !LRI,LRJ,LRA
    if (LINE == 26) call COMP_LOOP_G(5,LRI,LRJ,LRS,LRA,VLOP0,VLOP1,WL0,LIST0,WL1,LIST1)
    !LRI,LRJ,LRS,LRA
    if (LINE == 28) call COMP_LOOP_G(7,LRI,LRJ,LRS,LRA,VLOP0,VLOP1,WL0,LIST0,WL1,LIST1)
    !LRI,LRJ,LRS,LRA
    if (LINE == 29) call COMP_LOOP_G(6,LRI,LRJ,LRS,LRA,VLOP0,VLOP1,WL0,LIST0,WL1,LIST1)
    !WL = -VLOP1*vint_ci(LIST)    !1.1 VLOP0=0
    if (JB_SYS > 0) then
      VLOP1 = W1*W1ST3
      VLOP0 = Zero
      !LRI,LRJ,LRA
      if (LINE == 26) call COMP_LOOP_G(5,LRI,LRJ,LRS,LRA,VLOP0,VLOP1,WL0_1,LIST0_1,WL1_1,LIST1_1)
      !LRI,LRJ,LRS,LRA
      if (LINE == 28) call COMP_LOOP_G(7,LRI,LRJ,LRS,LRA,VLOP0,VLOP1,WL0_1,LIST0_1,WL1_1,LIST1_1)
      !LRI,LRJ,LRS,LRA
      if (LINE == 29) call COMP_LOOP_G(6,LRI,LRJ,LRS,LRA,VLOP0,VLOP1,WL0_1,LIST0_1,WL1_1,LIST1_1)
    end if
    !WL1 = -VLOP1*vint_ci(LIST)
    do LRK=LRJ+1,NORB_DZ
      LMK = LSM_INN(LRK)
      if (Mul(LMK,LMI) /= JML) cycle
      if (Mul(LMK,LMJ) /= JMR) cycle
      IWDS = JUST(LRI,LRK)
      IWDT = JUST(LRJ,LRK)
      !call PRODAB(3,JPEL,IWDS,IWDT,JWL,JWR,WL,JPER)
      !call PRODAB_1(3,JPEL,IWDS,IWDT,JWL,JWR,WL2,JPER,LIST2,LIST3)
      call PRODAB_2(3,JPEL,IWDS,IWDT,JWL,JWR,WL0,JPER,LIST0)
      if (LIST1 /= 0) call PRODAB_2(3,JPEL,IWDS,IWDT,JWL,JWR,WL1,JPER,LIST1)

      if (JB_SYS > 0) then
        IWDS = JUST(LRK,LRI)
        !call PRODAB(3,JPEL,IWDS,IWDT,JWL,JWR,WL1,JPER)
        !call PRODAB_1(3,JPEL,IWDS,IWDT,JWL,JWR,WL2_1,JPER,LIST2_1,LIST3_1)
        call PRODAB_2(3,JPEL,IWDS,IWDT,JWL,JWR,WL0_1,JPER,LIST0_1)
        if (LIST1_1 /= 0) call PRODAB_2(3,JPEL,IWDS,IWDT,JWL,JWR,WL1_1,JPER,LIST1_1)

      end if
    end do
    ! ST(2-4) Ar(23)-C'(12)-Bl(32)-
    do LRK=LRI+1,LRJ-1
      LMK = LSM_INN(LRK)
      if (Mul(LMK,LMI) /= JML) cycle
      if (Mul(LMK,LMJ) /= JMR) cycle
      IWDS = JUST(LRI,LRK)
      IWDT = JUST(LRK,LRJ)
      !call PRODAB(3,JPEL,IWDS,IWDT,JWL,JWR,-WL,JPER)
      !call PRODAB_1(3,JPEL,IWDS,IWDT,JWL,JWR,-WL2,JPER,LIST2,LIST3
      call PRODAB_2(3,JPEL,IWDS,IWDT,JWL,JWR,-WL0,JPER,LIST0)
      if (LIST1 /= 0) call PRODAB_2(3,JPEL,IWDS,IWDT,JWL,JWR,-WL1,JPER,LIST1)

      ! ST(2-3) Ar(13)-C'(22)-Bl(32)-
      if (JB_SYS > 0) then
        IWDS = JUST(LRK,LRI)
        !call PRODAB(3,JPEL,IWDS,IWDT,JWL,JWR,-WL1,JPER)
        !call PRODAB_1(3,JPEL,IWDS,IWDT,JWL,JWR,-WL2_1,JPER,LIST2_1,LIST3_1)
        call PRODAB_2(3,JPEL,IWDS,IWDT,JWL,JWR,-WL0_1,JPER,LIST0_1)
        if (LIST1_1 /= 0) call PRODAB_2(3,JPEL,IWDS,IWDT,JWL,JWR,-WL1_1,JPER,LIST1_1)

      end if
    end do
  end do
end do

end subroutine ST_HEAD_DBL_TAIL_ACT_G
