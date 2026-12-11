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

subroutine TT_HEAD_DBL_TAIL_ACT_G(LRA)

use gugaci_global, only: jml, jmr, jpad, jpadl, jpel, jper, just, jwl, jwr, line, lrs, lsm_inn, norb_dz, norb_frz, w0, w0_tt, w1, &
                         w1_tt
use Symmetry_Info, only: Mul
use Constants, only: Zero
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: lra
integer(kind=iwp) :: iwdl, iwdr, jmlr, list0, list1, lmi, lmij, lmj, lmk, lmki, lmkj, lri, lrj, lrk, ni
real(kind=wp) :: vlop0, vlop1, w0tt1, w0tt2, w0tt3, w1tt1, w1tt2, wl0, wl1

! TT(11-1) (22)Ar(23)-Bl(32)-
! TT(11-1) Ar(23)-C'(22)-Bl(32)-
! TT(11-1) Ar(23)-Bl(32)-C"(22)-
! TT(11-2) (22)Drl(22)-
! TT(11-2) Drl(22)-C"(22)-
! TT(11-3) (22)Drl(33)-
! TT(11-3) Drl(33)-C"(22)-
! TT(11-3) Drl(33)-C"(22)-C"(22)-
do LRI=NORB_FRZ+1,NORB_DZ-1
  LMI = LSM_INN(LRI)
  do LRJ=LRI+1,NORB_DZ
    LMJ = LSM_INN(LRJ)
    LMIJ = Mul(LMI,LMJ)
    JMLR = Mul(JML,JMR)
    if (LMIJ /= JMLR) cycle
    W0TT1 = W0_TT(1)
    W1TT1 = W1_TT(1)
    NI = mod(LRJ-LRI,2)
    if (NI == 0) then
      W0TT1 = -W0TT1
      W1TT1 = -W1TT1
    end if
    !LIST = LIST3(LRI,LRJ,LRB)
    VLOP0 = W0*W0TT1
    VLOP1 = W1*W1TT1
    !LRI,LRJ,LRA
    if (LINE == 26) call COMP_LOOP_G(5,LRI,LRJ,LRS,LRA,VLOP0,VLOP1,WL0,LIST0,WL1,LIST1)
    !LRI,LRJ,LRS,LRA
    if (LINE == 28) call COMP_LOOP_G(7,LRI,LRJ,LRS,LRA,VLOP0,VLOP1,WL0,LIST0,WL1,LIST1)
    !LRI,LRJ,LRS,LRA
    if (LINE == 29) call COMP_LOOP_G(6,LRI,LRJ,LRS,LRA,VLOP0,VLOP1,WL0,LIST0,WL1,LIST1)
    !WL = (VLOP0-VLOP1)*vint_ci(LIST)-2*VLOP0*vint_ci(LIST+1)
    ! TT(11-1) (22)Ar(23)-Bl(32)-
    do LRK=NORB_FRZ+1,LRI-1
      LMK = LSM_INN(LRK)
      LMKI = Mul(LMK,LMI)
      LMKJ = Mul(LMK,LMJ)
      if ((LMKI == JML) .and. (LMKJ == JMR)) then
        IWDL = JUST(LRK,LRI)
        IWDR = JUST(LRK,LRJ)
        !call PRODAB(3,JPEL,IWDL,IWDR,JWL,JWR,WL,JPER)
        !call PRODAB_1(3,JPEL,IWDL,IWDR,JWL,JWR,WL2,JPER,LIST2,LIST3)
        call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,WL0,JPER,LIST0)
        if (LIST1 /= 0) call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,WL1,JPER,LIST1)

      end if
    end do
    ! TT(11-1) Ar(23)-Bl(32)-C"(22)-    ACT -C"-
    do LRK=LRJ+1,NORB_DZ
      LMK = LSM_INN(LRK)
      LMKI = Mul(LMK,LMI)
      LMKJ = Mul(LMK,LMJ)
      if ((LMKI == JML) .and. (LMKJ == JMR)) then
        IWDL = JUST(LRI,LRK)
        IWDR = JUST(LRJ,LRK)
        !call PRODAB(3,JPEL,IWDL,IWDR,JWL,JWR,WL,JPER)
        !call PRODAB_1(3,JPEL,IWDL,IWDR,JWL,JWR,WL2,JPER,LIST2,LIST3)
        call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,WL0,JPER,LIST0)
        if (LIST1 /= 0) call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,WL1,JPER,LIST1)

      end if
    end do
    ! TT(11-1) Ar(23)-C'(22)-Bl(32)-    ACT -C"-
    do LRK=LRI+1,LRJ-1
      LMK = LSM_INN(LRK)
      LMKI = Mul(LMK,LMI)
      LMKJ = Mul(LMK,LMJ)
      if ((LMKI == JML) .and. (LMKJ == JMR)) then
        IWDL = JUST(LRI,LRK)
        IWDR = JUST(LRK,LRJ)
        !call PRODAB(3,JPEL,IWDL,IWDR,JWL,JWR,-WL,JPER)
        !call PRODAB_1(3,JPEL,IWDL,IWDR,JWL,JWR,-WL2,JPER,LIST2,LIST3
        call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,-WL0,JPER,LIST0)
        if (LIST1 /= 0) call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,-WL1,JPER,LIST1)

      end if
    end do
  end do
end do

if (JPAD /= JPADL) return
if (JWL >= JWR) return

W0TT2 = W0_TT(2)
W1TT2 = W1_TT(2)
W0TT3 = W0_TT(3)

do LRI=NORB_FRZ+1,NORB_DZ-1
  LMI = LSM_INN(LRI)
  do LRJ=LRI+1,NORB_DZ
    LMJ = LSM_INN(LRJ)
    LMIJ = Mul(LMI,LMJ)
    if ((LMIJ /= JML) .or. (LMIJ /= JMR)) cycle
    if (JWL >= JWR) cycle
    ! TT(11-2) (22)Drl(22)-
    ! TT(11-2) Drl(22)-C"(22)-
    IWDL = JUST(LRI,LRJ)
    IWDR = IWDL
    VLOP0 = W0*W0TT2
    VLOP1 = W1*W1TT2
    !LRJ,LRA
    if (LINE == 26) call COMP_LOOP_G(9,LRJ,0,0,LRA,VLOP0,VLOP1,WL0,LIST0,WL1,LIST1)
    !LRJ,LRS,LRA
    if (LINE == 28) call COMP_LOOP_G(12,LRJ,0,LRS,LRA,VLOP0,VLOP1,WL0,LIST0,WL1,LIST1)
    !LRJ,LRS,LRA
    if (LINE == 29) call COMP_LOOP_G(11,LRJ,0,LRS,LRA,VLOP0,VLOP1,WL0,LIST0,WL1,LIST1)

    !call PRODAB_1(3,JPEL,IWDL,IWDR,JWL,JWR,WL2,JPER,LIST2,LIST3)
    call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,WL0,JPER,LIST0)
    if (LIST1 /= 0) call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,WL1,JPER,LIST1)

    !LRI,LRA
    if (LINE == 26) call COMP_LOOP_G(9,LRI,0,0,LRA,VLOP0,VLOP1,WL0,LIST0,WL1,LIST1)
    !LRI,LRS,LRA
    if (LINE == 28) call COMP_LOOP_G(12,LRI,0,LRS,LRA,VLOP0,VLOP1,WL0,LIST0,WL1,LIST1)
    !LRI,LRS,LRA
    if (LINE == 29) call COMP_LOOP_G(11,LRI,0,LRS,LRA,VLOP0,VLOP1,WL0,LIST0,WL1,LIST1)
    !call PRODAB_1(3,JPEL,IWDL,IWDR,JWL,JWR,WL2,JPER,LIST2,LIST3)
    call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,WL0,JPER,LIST0)
    if (LIST1 /= 0) call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,WL1,JPER,LIST1)

    !WL = WL+WLTMP
    !WL = (VLOP0-VLOP1)*(VOINT(LRB,LRI)+VOINT(LRB,LRJ))
    VLOP0 = W0*W0TT3
    VLOP1 = Zero
    do LRK=1,NORB_DZ
      if (LRK == LRI) cycle
      if (LRK == LRJ) cycle
      ! TT(11-3) Drl(33)-C"(22)-C"(22)-
      ! TT(11-3) (22)Drl(33)-C"(22)-
      ! TT(11-3) (22)(22)Drl(33)-
      !LRK,LRA
      if (LINE == 26) call COMP_LOOP_G(9,LRK,0,0,LRA,VLOP0,VLOP1,WL0,LIST0,WL1,LIST1)
      !LRK,LRS,LRA
      if (LINE == 28) call COMP_LOOP_G(12,LRK,0,LRS,LRA,VLOP0,VLOP1,WL0,LIST0,WL1,LIST1)
      !LRK,LRS,LRA
      if (LINE == 29) call COMP_LOOP_G(11,LRK,0,LRS,LRA,VLOP0,VLOP1,WL0,LIST0,WL1,LIST1)
      !WL = WL+WLTMP
      !call PRODAB_1(3,JPEL,IWDL,IWDR,JWL,JWR,WL2,JPER,LIST2,LIST3)
      call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,WL0,JPER,LIST0)
      if (LIST1 /= 0) call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,WL1,JPER,LIST1)

    end do
    !call PRODAB(3,JPEL,IWDL,IWDR,JWL,JWR,WL,JPER)
  end do
end do

end subroutine TT_HEAD_DBL_TAIL_ACT_G
