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

subroutine TTS_HEAD_DBL_TAIL_ACT_G(LRA)

use gugaci_global, only: jml, jmr, jpel, jper, just, jwl, jwr, line, lrs, lsm_inn, norb_dz, norb_frz, w1, w1_t1s
use Symmetry_Info, only: Mul
use Constants, only: Zero
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: lra
integer(kind=iwp) :: iwdl, iwdr, list0, list1, lmi, lmij, lmj, lmk, lri, lrj, lrk, ni
real(kind=wp) :: vlop0, vlop1, w1t1s1, w1t1s2, w1t1s3, w1t1s4, w1t1s5, w1t1s6, w1t1s7, wl0, wl1

! T1S(5-1)   Ar(13)-Bl(10)-
! T1S(5-2)   Ar(13)-Bl(32)-
! T1S(5-2)   Ar(13)-C'(11)-Bl(32)-
! T1S(5-3)   Ar(13)-Bl(31)-C"(12)-
! T1S(5-4)   Ar(13)-Bl(32)-C"(11)-
! T1S(5-5)   Drl(12)-
! T1S(5-6)   Drl(12)-C"(12)-
! T1S(5-7)   Drl(12)-C"(11)-
do LRI=NORB_FRZ+1,NORB_DZ
  LMI = LSM_INN(LRI)
  do LRJ=LRI+1,NORB_DZ
    LMJ = LSM_INN(LRJ)
    LMIJ = Mul(LMI,LMJ)
    W1T1S1 = W1_T1S(1)
    W1T1S2 = W1_T1S(2)
    W1T1S3 = W1_T1S(3)
    W1T1S4 = W1_T1S(4)
    W1T1S5 = W1_T1S(5)
    W1T1S6 = W1_T1S(6)
    W1T1S7 = W1_T1S(7)
    NI = mod(LRJ-LRI,2)
    if (NI == 0) then
      W1T1S1 = -W1T1S1
      W1T1S2 = -W1T1S2
      W1T1S3 = -W1T1S3
      W1T1S4 = -W1T1S4
      !W1T1S5 = -W1T1S5
      !W1T1S6 = -W1T1S6
      !W1T1S7 = -W1T1S7
    end if
    !LIST = LIST3(LRI,LRJ,LRB)
    if ((JML == LMIJ) .and. (JMR == 1)) then
      ! T1S(5-1)   Ar(13)-Bl(10)-
      VLOP1 = W1*W1T1S1
      VLOP0 = Zero
      !LRI,LRJ,LRA
      if (LINE == 26) call COMP_LOOP_G(5,LRI,LRJ,LRS,LRA,VLOP0,VLOP1,WL0,LIST0,WL1,LIST1)
      !LRI,LRJ,LRS,LRA
      if (LINE == 28) call COMP_LOOP_G(7,LRI,LRJ,LRS,LRA,VLOP0,VLOP1,WL0,LIST0,WL1,LIST1)
      !LRI,LRJ,LRS,LRA
      if (LINE == 29) call COMP_LOOP_G(6,LRI,LRJ,LRS,LRA,VLOP0,VLOP1,WL0,LIST0,WL1,LIST1)
      !WL = -VLOP1*VINT_CI(LIST)
      IWDL = JUST(LRI,LRJ)
      IWDR = JUST(LRJ,LRJ)
      !call PRODAB(3,JPEL,IWDL,IWDR,JWL,JWR,WL,JPER)
      !call PRODAB_1(3,JPEL,IWDL,IWDR,JWL,JWR,WL2,JPER,LIST2,LIST3)
      call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,WL0,JPER,LIST0)
      if (LIST1 /= 0) call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,WL1,JPER,LIST1)
    end if
    VLOP1 = W1*W1T1S2
    VLOP0 = Zero
    !LRI,LRJ,LRA
    if (LINE == 26) call COMP_LOOP_G(5,LRI,LRJ,LRS,LRA,VLOP0,VLOP1,WL0,LIST0,WL1,LIST1)
    !LRI,LRJ,LRS,LRA
    if (LINE == 28) call COMP_LOOP_G(7,LRI,LRJ,LRS,LRA,VLOP0,VLOP1,WL0,LIST0,WL1,LIST1)
    !LRI,LRJ,LRS,LRA
    if (LINE == 29) call COMP_LOOP_G(6,LRI,LRJ,LRS,LRA,VLOP0,VLOP1,WL0,LIST0,WL1,LIST1)
    !WL = -VLOP1*VINT_CI(LIST)
    do LRK=NORB_FRZ+1,LRI-1
      LMK = LSM_INN(LRK)
      ! T1S(5-2)   (11)Ar(13)-Bl(32)-
      if ((JML /= Mul(LMK,LMI)) .or. (JMR /= Mul(LMK,LMJ))) cycle
      !VLOP1 = W1*W1T1S2
      !WL = -VLOP1*VINT_CI(LIST)
      IWDL = JUST(LRK,LRI)
      IWDR = JUST(LRJ,LRK)
      !call PRODAB(3,JPEL,IWDL,IWDR,JWL,JWR,WL,JPER)
      !call PRODAB_1(3,JPEL,IWDL,IWDR,JWL,JWR,WL2,JPER,LIST2,LIST3)
      call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,WL0,JPER,LIST0)
      if (LIST1 /= 0) call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,WL1,JPER,LIST1)

    end do
    do LRK=LRI+1,LRJ-1
      LMK = LSM_INN(LRK)
      ! T1S(5-2)   Ar(13)-C'(11)-Bl(32)-
      if ((JML /= Mul(LMI,LMK)) .or. (JMR /= Mul(LMK,LMJ))) cycle
      !VLOP1 = W1*W1T1S2
      !WL = -VLOP1*VINT_CI(LIST)
      IWDL = JUST(LRI,LRK)
      IWDR = JUST(LRJ,LRK)
      !call PRODAB(3,JPEL,IWDL,IWDR,JWL,JWR,-WL,JPER)
      !call PRODAB_1(3,JPEL,IWDL,IWDR,JWL,JWR,-WL2,JPER,LIST2,LIST3
      call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,-WL0,JPER,LIST0)
      if (LIST1 /= 0) call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,-WL1,JPER,LIST1)

    end do
    VLOP1 = W1*W1T1S3
    VLOP0 = Zero
    !LRI,LRJ,LRA
    if (LINE == 26) call COMP_LOOP_G(5,LRI,LRJ,LRS,LRA,VLOP0,VLOP1,WL0,LIST0,WL1,LIST1)
    !LRI,LRJ,LRS,LRA
    if (LINE == 28) call COMP_LOOP_G(7,LRI,LRJ,LRS,LRA,VLOP0,VLOP1,WL0,LIST0,WL1,LIST1)
    !LRI,LRJ,LRS,LRA
    if (LINE == 29) call COMP_LOOP_G(6,LRI,LRJ,LRS,LRA,VLOP0,VLOP1,WL0,LIST0,WL1,LIST1)
    do LRK=LRJ+1,NORB_DZ
      LMK = LSM_INN(LRK)
      ! T1S(5-3)   Ar(13)-Bl(31)-C"(12)-
      if ((JML /= Mul(LMI,LMK)) .or. (JMR /= Mul(LMJ,LMK))) cycle
      !VLOP1 = W1*W1T1S3
      !WL = -VLOP1*VINT_CI(LIST)
      IWDL = JUST(LRI,LRK)
      IWDR = JUST(LRK,LRJ)
      !call PRODAB(3,JPEL,IWDL,IWDR,JWL,JWR,WL,JPER)
      !call PRODAB_1(3,JPEL,IWDL,IWDR,JWL,JWR,WL2,JPER,LIST2,LIST3)
      call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,WL0,JPER,LIST0)
      if (LIST1 /= 0) call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,WL1,JPER,LIST1)

    end do
    VLOP1 = W1*W1T1S4
    VLOP0 = Zero
    !LRI,LRJ,LRA
    if (LINE == 26) call COMP_LOOP_G(5,LRI,LRJ,LRS,LRA,VLOP0,VLOP1,WL0,LIST0,WL1,LIST1)
    !LRI,LRK,LRS,LRA
    if (LINE == 28) call COMP_LOOP_G(7,LRI,LRJ,LRS,LRA,VLOP0,VLOP1,WL0,LIST0,WL1,LIST1)
    !LRI,LRK,LRS,LRA
    if (LINE == 29) call COMP_LOOP_G(6,LRI,LRJ,LRS,LRA,VLOP0,VLOP1,WL0,LIST0,WL1,LIST1)
    !WL = -VLOP1*VINT_CI(LIST)
    do LRK=LRJ+1,NORB_DZ
      LMK = LSM_INN(LRK)
      ! T1S(5-4)   Ar(13)-Bl(32)-C"(11)-
      if ((JML /= Mul(LMI,LMK)) .or. (JMR /= Mul(LMJ,LMK))) cycle
      IWDL = JUST(LRI,LRK)
      IWDR = JUST(LRJ,LRK)
      !call PRODAB(3,JPEL,IWDL,IWDR,JWL,JWR,WL,JPER)
      !call PRODAB_1(3,JPEL,IWDL,IWDR,JWL,JWR,WL2,JPER,LIST2,LIST3)
      call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,WL0,JPER,LIST0)
      if (LIST1 /= 0) call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,WL1,JPER,LIST1)
    end do
    if ((LMIJ == JML) .and. (LMIJ == JMR)) then
      ! T1S(5-5)   (11)Drl(12)-
      VLOP1 = W1*W1T1S5
      VLOP0 = Zero
      !LRJ,LRA
      if (LINE == 26) call COMP_LOOP_G(9,LRJ,0,0,LRA,VLOP0,VLOP1,WL0,LIST0,WL1,LIST1)
      !LRJ,LRS,LRA
      if (LINE == 28) call COMP_LOOP_G(12,LRJ,0,LRS,LRA,VLOP0,VLOP1,WL0,LIST0,WL1,LIST1)
      !LRJ,LRS,LRA
      if (LINE == 29) call COMP_LOOP_G(11,LRJ,0,LRS,LRA,VLOP0,VLOP1,WL0,LIST0,WL1,LIST1)
      !WL = -VLOP1*VOINT(LRB,LRJ)
      IWDL = JUST(LRI,LRJ)
      IWDR = JUST(LRJ,LRI)
      !call PRODAB(3,JPEL,IWDL,IWDR,JWL,JWR,WL,JPER)
      !call PRODAB_1(3,JPEL,IWDL,IWDR,JWL,JWR,WL2,JPER,LIST2,LIST3)
      call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,WL0,JPER,LIST0)
      if (LIST1 /= 0) call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,WL1,JPER,LIST1)

      ! T1S(5-6)   Drl(11)-C"(12)-
      VLOP1 = W1*W1T1S6
      VLOP0 = Zero
      !LRI,LRA
      if (LINE == 26) call COMP_LOOP_G(9,LRI,0,0,LRA,VLOP0,VLOP1,WL0,LIST0,WL1,LIST1)
      !LRI,LRS,LRA
      if (LINE == 28) call COMP_LOOP_G(12,LRI,0,LRS,LRA,VLOP0,VLOP1,WL0,LIST0,WL1,LIST1)
      !LRI,LRS,LRA
      if (LINE == 29) call COMP_LOOP_G(11,LRI,0,LRS,LRA,VLOP0,VLOP1,WL0,LIST0,WL1,LIST1)
      !WL = -VLOP1*VOINT(LRB,LRI)
      IWDL = JUST(LRI,LRJ)
      IWDR = JUST(LRJ,LRI)
      !call PRODAB(3,JPEL,IWDL,IWDR,JWL,JWR,WL,JPER)
      !call PRODAB_1(3,JPEL,IWDL,IWDR,JWL,JWR,WL2,JPER,LIST2,LIST3)
      call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,WL0,JPER,LIST0)
      if (LIST1 /= 0) call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,WL1,JPER,LIST1)

      ! T1S(5-7)   Drl(12)-C"(11)-
      VLOP1 = W1*W1T1S7
      VLOP0 = Zero
      !LRI,LRA
      if (LINE == 26) call COMP_LOOP_G(9,LRI,0,0,LRA,VLOP0,VLOP1,WL0,LIST0,WL1,LIST1)
      !LRI,LRS,LRA
      if (LINE == 28) call COMP_LOOP_G(12,LRI,0,LRS,LRA,VLOP0,VLOP1,WL0,LIST0,WL1,LIST1)
      !LRI,LRS,LRA
      if (LINE == 29) call COMP_LOOP_G(11,LRI,0,LRS,LRA,VLOP0,VLOP1,WL0,LIST0,WL1,LIST1)
      !WL = -VLOP1*VOINT(LRB,LRI)
      IWDL = JUST(LRI,LRJ)
      IWDR = IWDL
      !call PRODAB(3,JPEL,IWDL,IWDR,JWL,JWR,WL,JPER)
      !call PRODAB_1(3,JPEL,IWDL,IWDR,JWL,JWR,WL2,JPER,LIST2,LIST3)
      call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,WL0,JPER,LIST0)
      if (LIST1 /= 0) call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,WL1,JPER,LIST1)

    end if
  end do
end do

end subroutine TTS_HEAD_DBL_TAIL_ACT_G
