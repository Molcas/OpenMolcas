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

subroutine TS_HEAD_DBL_TAIL_ACT_G(LRA)

use gugaci_global, only: jb_sys, jml, jmr, jpel, jper, just, jwl, jwr, line, lrs, lsm_inn, norb_dz, norb_frz, w1, w1_ts
use Symmetry_Info, only: Mul
use Constants, only: Zero
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: lra
integer(kind=iwp) :: iwds, iwdt, list0, list1, lmi, lmij, lmj, lmk, lri, lrj, lrk, ni
real(kind=wp) :: vlop0, vlop1, w1ts1, w1ts2, w1ts3, w1ts4, wl0, wl1

! TS(3-1) Ar(23)-Bl(20)-
! TS(3-2) (22)Ar(23)-Bl(31)-
! TS(3-2) Ar(23)-C'(22)-Bl(31)-
! TS(3-3) Ar(23)-Bl(31)-C"(22)-
! TS(3-4) Ar(23)-Bl(32)-C"(21)-
do LRI=NORB_FRZ+1,NORB_DZ
  LMI = LSM_INN(LRI)
  do LRJ=LRI+1,NORB_DZ
    LMJ = LSM_INN(LRJ)
    LMIJ = Mul(LMI,LMJ)
    W1TS1 = W1_TS(1)
    W1TS2 = W1_TS(2)
    W1TS3 = W1_TS(3)
    W1TS4 = W1_TS(4)
    NI = mod(LRJ-LRI,2)
    if (NI == 0) then
      W1TS1 = -W1TS1
      W1TS2 = -W1TS2
      W1TS3 = -W1TS3
      W1TS4 = -W1TS4
    end if
    !LIST = LIST3(LRI,LRJ,LRB)
    !-------------------------------------------------------------------
    ! TS(3-1) Ar(23)-Bl(20)-
    if ((JMR == 1) .and. (LMIJ == JML)) then
      IWDT = JUST(LRI,LRJ)
      IWDS = JUST(LRJ,LRJ)
      VLOP1 = W1*W1TS1             !D3-1
      VLOP0 = Zero
      !LRI,LRJ,LRA
      if (LINE == 26) call COMP_LOOP_G(5,LRI,LRJ,LRS,LRA,VLOP0,VLOP1,WL0,LIST0,WL1,LIST1)
      !LRI,LRJ,LRS,LRA
      if (LINE == 28) call COMP_LOOP_G(7,LRI,LRJ,LRS,LRA,VLOP0,VLOP1,WL0,LIST0,WL1,LIST1)
      !LRI,LRJ,LRS,LRA
      if (LINE == 29) call COMP_LOOP_G(6,LRI,LRJ,LRS,LRA,VLOP0,VLOP1,WL0,LIST0,WL1,LIST1)
      !WL=  -VLOP1*(VINT_CI(LIST))    !2.2 vlop0=0
      !call PRODAB(3,JPEL,IWDT,IWDS,JWL,JWR,WL,JPER)
      !call PRODAB_1(3,JPEL,IWDT,IWDS,JWL,JWR,WL2,JPER,LIST2,LIST3)
      call PRODAB_2(3,JPEL,IWDT,IWDS,JWL,JWR,WL0,JPER,LIST0)
      if (LIST1 /= 0) call PRODAB_2(3,JPEL,IWDT,IWDS,JWL,JWR,WL1,JPER,LIST1)
    end if
    !-------------------------------------------------------------------
    VLOP1 = W1*W1TS2             !D3-2
    VLOP0 = Zero
    !LRI,LRJ,LRA
    if (LINE == 26) call COMP_LOOP_G(5,LRI,LRJ,LRS,LRA,VLOP0,VLOP1,WL0,LIST0,WL1,LIST1)
    !LRI,LRJ,LRS,LRA
    if (LINE == 28) call COMP_LOOP_G(7,LRI,LRJ,LRS,LRA,VLOP0,VLOP1,WL0,LIST0,WL1,LIST1)
    !LRI,LRJ,LRS,LRA
    if (LINE == 29) call COMP_LOOP_G(6,LRI,LRJ,LRS,LRA,VLOP0,VLOP1,WL0,LIST0,WL1,LIST1)
    !WL = -VLOP1*(VINT_CI(LIST))    !2.2 vlop0=0
    ! TS(3-2) (22)Ar(23)-Bl(31)-
    do LRK=NORB_FRZ+1,LRI-1
      LMK = LSM_INN(LRK)
      if ((Mul(LMK,LMI) /= JML) .or. (Mul(LMK,LMJ) /= JMR)) cycle
      IWDT = JUST(LRK,LRI)
      IWDS = JUST(LRK,LRJ)
      !call PRODAB(3,JPEL,IWDT,IWDS,JWL,JWR,WL,JPER)
      !call PRODAB_1(3,JPEL,IWDT,IWDS,JWL,JWR,WL2,JPER,LIST2,LIST3)
      call PRODAB_2(3,JPEL,IWDT,IWDS,JWL,JWR,WL0,JPER,LIST0)
      if (LIST1 /= 0) call PRODAB_2(3,JPEL,IWDT,IWDS,JWL,JWR,WL1,JPER,LIST1)
    end do

    ! TS(3-2) Ar(23)-C'(22)-Bl(31)-
    do LRK=LRI+1,LRJ-1
      LMK = LSM_INN(LRK)
      if ((Mul(LMK,LMI) /= JML) .or. (Mul(LMK,LMJ) /= JMR)) cycle
      IWDT = JUST(LRI,LRK)
      IWDS = JUST(LRK,LRJ)
      !call PRODAB(3,JPEL,IWDT,IWDS,JWL,JWR,-WL,JPER)
      !call PRODAB_1(3,JPEL,IWDT,IWDS,JWL,JWR,-WL2,JPER,LIST2,LIST3
      call PRODAB_2(3,JPEL,IWDT,IWDS,JWL,JWR,-WL0,JPER,LIST0)
      if (LIST1 /= 0) call PRODAB_2(3,JPEL,IWDT,IWDS,JWL,JWR,-WL1,JPER,LIST1)
    end do

    !-------------------------------------------------------------------
    ! TS(3-4) Ar(23)-Bl(32)-C"(21)-
    VLOP1 = W1*W1TS4             !D3-4
    VLOP0 = Zero
    !LRI,LRJ,LRA
    if (LINE == 26) call COMP_LOOP_G(5,LRI,LRJ,LRS,LRA,VLOP0,VLOP1,WL0,LIST0,WL1,LIST1)
    !LRI,LRJ,LRS,LRA
    if (LINE == 28) call COMP_LOOP_G(7,LRI,LRJ,LRS,LRA,VLOP0,VLOP1,WL0,LIST0,WL1,LIST1)
    !LRI,LRJ,LRS,LRA
    if (LINE == 29) call COMP_LOOP_G(6,LRI,LRJ,LRS,LRA,VLOP0,VLOP1,WL0,LIST0,WL1,LIST1)
    do LRK=LRJ+1,NORB_DZ
      LMK = LSM_INN(LRK)
      if ((Mul(LMK,LMI) /= JML) .or. (Mul(LMK,LMJ) /= JMR)) cycle
      IWDT = JUST(LRI,LRK)
      IWDS = JUST(LRJ,LRK)
      !call PRODAB(3,JPEL,IWDT,IWDS,JWL,JWR,WL,JPER)
      !call PRODAB_1(3,JPEL,IWDT,IWDS,JWL,JWR,WL2,JPER,LIST2,LIST3)
      call PRODAB_2(3,JPEL,IWDT,IWDS,JWL,JWR,WL0,JPER,LIST0)
      if (LIST1 /= 0) call PRODAB_2(3,JPEL,IWDT,IWDS,JWL,JWR,WL1,JPER,LIST1)

    end do

    !-------------------------------------------------------------------
    ! TS(3-3) Ar(23)-Bl(31)-C"(22)-
    if (JB_SYS > 0) then
      VLOP1 = W1*W1TS3             !D3-4
      VLOP0 = Zero
      !LRI,LRJ,LRA
      if (LINE == 26) call COMP_LOOP_G(5,LRI,LRJ,LRS,LRA,VLOP0,VLOP1,WL0,LIST0,WL1,LIST1)
      !LRI,LRJ,LRS,LRA
      if (LINE == 28) call COMP_LOOP_G(7,LRI,LRJ,LRS,LRA,VLOP0,VLOP1,WL0,LIST0,WL1,LIST1)
      !LRI,LRJ,LRS,LRA
      if (LINE == 29) call COMP_LOOP_G(6,LRI,LRJ,LRS,LRA,VLOP0,VLOP1,WL0,LIST0,WL1,LIST1)
      !WL = -VLOP1*VINT_CI(LIST)    !2.2 vlop0=0
      do LRK=LRJ+1,NORB_DZ
        LMK = LSM_INN(LRK)
        if ((Mul(LMK,LMI) /= JML) .or. (Mul(LMK,LMJ) /= JMR)) cycle
        IWDT = JUST(LRI,LRK)
        IWDS = JUST(LRK,LRJ)
        !call PRODAB(3,JPEL,IWDT,IWDS,JWL,JWR,WL,JPER)
        !call PRODAB_1(3,JPEL,IWDT,IWDS,JWL,JWR,WL2,JPER,LIST2,LIST3)
        call PRODAB_2(3,JPEL,IWDT,IWDS,JWL,JWR,WL0,JPER,LIST0)
        if (LIST1 /= 0) call PRODAB_2(3,JPEL,IWDT,IWDS,JWL,JWR,WL1,JPER,LIST1)

      end do
    end if
  end do
end do

end subroutine TS_HEAD_DBL_TAIL_ACT_G
