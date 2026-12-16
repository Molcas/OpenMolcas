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

subroutine STT_HEAD_DBL_TAIL_ACT_G(LRA)

use gugaci_global, only: jml, jmr, jpel, jper, just, jwl, jwr, line, lrs, lsm_inn, norb_dz, norb_frz, w1, w1_st1
use Symmetry_Info, only: Mul
use Constants, only: Zero
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: lra
integer(kind=iwp) :: iwdl, iwdr, list0, list1, lmi, lmij, lmj, lmk, lri, lrj, lrk, ni
real(kind=wp) :: vlop0, vlop1, w1st1, w1st2, w1st3, w1st4, wl0, wl1

! ST1(4-1) Ar(01)-Bl(31)-
! ST1(4-2) (11)Ar(23)-Bl(31)-
! ST1(4-3) Ar(13)-C'(21)-Bl(31)-
! ST1(4-3) Ar(13)-Bl(31)-C"(21)-
! ST1(4-4) Ar(23)-C'(11)-Bl(31)-
! ST1(4-4) Ar(23)-Bl(31)-C"(11)-
do LRI=NORB_FRZ+1,NORB_DZ-1
  LMI = LSM_INN(LRI)
  do LRJ=LRI+1,NORB_DZ
    LMJ = LSM_INN(LRJ)
    LMIJ = Mul(LMI,LMJ)
    W1ST1 = W1_ST1(1)
    W1ST2 = W1_ST1(2)
    W1ST3 = W1_ST1(3)
    W1ST4 = W1_ST1(4)
    NI = mod(LRJ-LRI,2)
    if (NI == 0) then
      W1ST1 = -W1ST1
      W1ST2 = -W1ST2
      W1ST3 = -W1ST3
      W1ST4 = -W1ST4
    end if
    !      LIST=LIST3(LRI,LRJ,LRB)
    if ((JML == 1) .and. (LMIJ == JMR)) then
      ! ST1(4-1) Ar(01)-Bl(31)-
      IWDL = JUST(LRI,LRI)
      IWDR = JUST(LRI,LRJ)
      VLOP1 = W1*W1ST1
      VLOP0 = Zero
      !LRI,LRJ,LRA
      if (LINE == 26) call COMP_LOOP_G(5,LRI,LRJ,LRS,LRA,VLOP0,VLOP1,WL0,LIST0,WL1,LIST1)
      !LRI,LRJ,LRS,LRA
      if (LINE == 28) call COMP_LOOP_G(7,LRI,LRJ,LRS,LRA,VLOP0,VLOP1,WL0,LIST0,WL1,LIST1)
      !LRI,LRJ,LRS,LRA
      if (LINE == 29) call COMP_LOOP_G(6,LRI,LRJ,LRS,LRA,VLOP0,VLOP1,WL0,LIST0,WL1,LIST1)
      !WL = -VLOP1*(VINT_CI(LIST))    !2.2 vlop0=0
      !call PRODAB(3,JPEL,IWDL,IWDR,JWL,JWR,WL,JPER)
      !call PRODAB_1(3,JPEL,IWDL,IWDR,JWL,JWR,WL2,JPER,LIST2,LIST3)
      call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,WL0,JPER,LIST0)
      if (LIST1 /= 0) call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,WL1,JPER,LIST1)
    end if
    ! ST1(4-2) (11)Ar(23)-Bl(31)-
    VLOP1 = W1*W1ST2
    VLOP0 = Zero
    !LRI,LRJ,LRA
    if (LINE == 26) call COMP_LOOP_G(5,LRI,LRJ,LRS,LRA,VLOP0,VLOP1,WL0,LIST0,WL1,LIST1)
    !LRI,LRJ,LRS,LRA
    if (LINE == 28) call COMP_LOOP_G(7,LRI,LRJ,LRS,LRA,VLOP0,VLOP1,WL0,LIST0,WL1,LIST1)
    !LRI,LRJ,LRS,LRA
    if (LINE == 29) call COMP_LOOP_G(6,LRI,LRJ,LRS,LRA,VLOP0,VLOP1,WL0,LIST0,WL1,LIST1)
    do LRK=NORB_FRZ+1,LRI-1
      LMK = LSM_INN(LRK)
      if ((Mul(LMK,LMI) /= JML) .or. (Mul(LMK,LMJ) /= JMR)) cycle
      !WL = -VLOP1*VINT_CI(LIST)
      IWDL = JUST(LRI,LRK)
      IWDR = JUST(LRK,LRJ)
      !call PRODAB(3,JPEL,IWDL,IWDR,JWL,JWR,WL,JPER)
      !call PRODAB_1(3,JPEL,IWDL,IWDR,JWL,JWR,WL2,JPER,LIST2,LIST3)
      call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,WL0,JPER,LIST0)
      if (LIST1 /= 0) call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,WL1,JPER,LIST1)
    end do
    VLOP1 = W1*W1ST4
    VLOP0 = Zero
    !LRI,LRJ,LRA
    if (LINE == 26) call COMP_LOOP_G(5,LRI,LRJ,LRS,LRA,VLOP0,VLOP1,WL0,LIST0,WL1,LIST1)
    !LRI,LRJ,LRS,LRA
    if (LINE == 28) call COMP_LOOP_G(7,LRI,LRJ,LRS,LRA,VLOP0,VLOP1,WL0,LIST0,WL1,LIST1)
    !LRI,LRJ,LRS,LRA
    if (LINE == 29) call COMP_LOOP_G(6,LRI,LRJ,LRS,LRA,VLOP0,VLOP1,WL0,LIST0,WL1,LIST1)
    ! ST1(4-4) Ar(23)-C'(11)-Bl(31)-
    do LRK=LRI+1,LRJ-1
      LMK = LSM_INN(LRK)
      if ((Mul(LMI,LMK) /= JML) .or. (Mul(LMK,LMJ) /= JMR)) cycle
      IWDL = JUST(LRI,LRK)
      IWDR = JUST(LRK,LRJ)
      !call PRODAB(3,JPEL,IWDL,IWDR,JWL,JWR,-WL,JPER)
      !call PRODAB_1(3,JPEL,IWDL,IWDR,JWL,JWR,-WL2,JPER,LIST2,LIST3
      call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,-WL0,JPER,LIST0)
      if (LIST1 /= 0) call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,-WL1,JPER,LIST1)
    end do
    ! ST1(4-4) Ar(23)-Bl(31)-C"(11)-
    do LRK=LRJ+1,NORB_DZ
      LMK = LSM_INN(LRK)
      if ((Mul(LMI,LMK) /= JML) .or. (Mul(LMJ,LMK) /= JMR)) cycle
      IWDL = JUST(LRI,LRK)
      IWDR = JUST(LRJ,LRK)
      !call PRODAB(3,JPEL,IWDL,IWDR,JWL,JWR,WL,JPER)
      !call PRODAB_1(3,JPEL,IWDL,IWDR,JWL,JWR,WL2,JPER,LIST2,LIST3)
      call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,WL0,JPER,LIST0)
      if (LIST1 /= 0) call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,WL1,JPER,LIST1)
    end do

    VLOP1 = W1*W1ST3
    VLOP0 = Zero
    !LRI,LRJ,LRA
    if (LINE == 26) call COMP_LOOP_G(5,LRI,LRJ,LRS,LRA,VLOP0,VLOP1,WL0,LIST0,WL1,LIST1)
    !LRI,LRJ,LRS,LRA
    if (LINE == 28) call COMP_LOOP_G(7,LRI,LRJ,LRS,LRA,VLOP0,VLOP1,WL0,LIST0,WL1,LIST1)
    !LRI,LRJ,LRS,LRA
    if (LINE == 29) call COMP_LOOP_G(6,LRI,LRJ,LRS,LRA,VLOP0,VLOP1,WL0,LIST0,WL1,LIST1)
    ! ST1(4-3) Ar(13)-C'(21)-Bl(31)-
    do LRK=LRI+1,LRJ-1
      LMK = LSM_INN(LRK)
      if ((Mul(LMI,LMK) /= JML) .or. (Mul(LMK,LMJ) /= JMR)) cycle
      IWDL = JUST(LRK,LRI)
      IWDR = JUST(LRK,LRJ)
      !call PRODAB(3,JPEL,IWDL,IWDR,JWL,JWR,-WL,JPER)
      !call PRODAB_1(3,JPEL,IWDL,IWDR,JWL,JWR,-WL2,JPER,LIST2,LIST3
      call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,-WL0,JPER,LIST0)
      if (LIST1 /= 0) call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,-WL1,JPER,LIST1)
    end do
    ! ST1(4-3) Ar(13)-Bl(31)-C"(21)-
    do LRK=LRJ+1,NORB_DZ
      LMK = LSM_INN(LRK)
      if ((Mul(LMI,LMK) /= JML) .or. (Mul(LMJ,LMK) /= JMR)) cycle
      IWDL = JUST(LRK,LRI)
      IWDR = JUST(LRJ,LRK)
      !call PRODAB(3,JPEL,IWDL,IWDR,JWL,JWR,WL,JPER)
      !call PRODAB_1(3,JPEL,IWDL,IWDR,JWL,JWR,WL2,JPER,LIST2,LIST3)
      call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,WL0,JPER,LIST0)
      if (LIST1 /= 0) call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,WL1,JPER,LIST1)
    end do
  end do
end do

end subroutine STT_HEAD_DBL_TAIL_ACT_G
