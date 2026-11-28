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

subroutine TTTT_HEAD_DBL_TAIL_ACT_G(LRA)

use gugaci_global, only: jml, jmr, jpad, jpadl, jpel, jper, just, jwl, jwr, line, lrs, lsm_inn, norb_dz, norb_frz, w0, w0_t1t1, &
                         w1, w1_t1t1
use Symmetry_Info, only: Mul
use Constants, only: Zero
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: lra
integer(kind=iwp) :: iwdl, iwdr, list0, list1, lmi, lmij, lmj, lmm, lri, lrj, lrk, lrm, ni
real(kind=wp) :: vlop0, vlop1, w0tt1, w1tt1, wl0, wl1

! T1T1(12-1)  Ar(13)-Bl(31)-
! T1T1(12-1)  Ar(13)-C'(11)-Bl(31)-
! T1T1(12-1)  Ar(13)-Bl(31)-C"(11)-
do LRI=NORB_FRZ+1,NORB_DZ-1
  LMI = LSM_INN(LRI)
  do LRJ=LRI+1,NORB_DZ
    LMJ = LSM_INN(LRJ)
    W0TT1 = W0_T1T1(1)
    W1TT1 = W1_T1T1(1)
    NI = mod(LRJ-LRI,2)
    if (NI == 0) then
      W0TT1 = -W0TT1
      W1TT1 = -W1TT1
    end if
    !LIST = LIST4(LRI,LRJ,LRA,LRB)
    VLOP0 = W0*W0TT1
    VLOP1 = W1*W1TT1
    !LRI,LRJ,LRA
    if (LINE == 26) call COMP_LOOP_G(5,LRI,LRJ,LRS,LRA,VLOP0,VLOP1,WL0,LIST0,WL1,LIST1)
    !LRI,LRJ,LRS,LRA
    if (LINE == 28) call COMP_LOOP_G(7,LRI,LRJ,LRS,LRA,VLOP0,VLOP1,WL0,LIST0,WL1,LIST1)
    !LRI,LRJ,LRS,LRA
    if (LINE == 29) call COMP_LOOP_G(6,LRI,LRJ,LRS,LRA,VLOP0,VLOP1,WL0,LIST0,WL1,LIST1)
    !WL = (VLOP0-VLOP1)*VINT_CI(LIST)-2*VLOP0*VINT_CI(LIST+1)
    ! T1T1(12-1)  (11)Ar(13)-Bl(31)-
    do LRM=NORB_FRZ+1,LRI-1
      LMM = LSM_INN(LRM)
      if ((JML /= Mul(LMI,LMM)) .or. (JMR /= Mul(LMM,LMJ))) cycle
      IWDL = JUST(LRM,LRI)
      IWDR = JUST(LRM,LRJ)
      !call PRODAB(3,JPEL,IWDL,IWDR,JWL,JWR,WL,JPER)
      !call PRODAB_1(3,JPEL,IWDL,IWDR,JWL,JWR,WL2,JPER,LIST2,LIST3)
      call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,WL0,JPER,LIST0)
      if (LIST1 /= 0) call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,WL1,JPER,LIST1)

    end do
    ! T1T1(12-1)  Ar(13)-Bl(31)-C"(11)-
    do LRM=LRJ+1,NORB_DZ
      LMM = LSM_INN(LRM)
      if ((JML /= Mul(LMI,LMM)) .or. (JMR /= Mul(LMM,LMJ))) cycle
      IWDL = JUST(LRI,LRM)
      IWDR = JUST(LRJ,LRM)
      !call PRODAB(3,JPEL,IWDL,IWDR,JWL,JWR,WL,JPER)
      !call PRODAB_1(3,JPEL,IWDL,IWDR,JWL,JWR,WL2,JPER,LIST2,LIST3)
      call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,WL0,JPER,LIST0)
      if (LIST1 /= 0) call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,WL1,JPER,LIST1)

    end do
    ! T1T1(12-1)  Ar(13)-C'(11)-Bl(31)-
    do LRM=LRI+1,LRJ-1
      LMM = LSM_INN(LRM)
      if ((JML /= Mul(LMI,LMM)) .or. (JMR /= Mul(LMM,LMJ))) cycle
      IWDL = JUST(LRI,LRM)
      IWDR = JUST(LRM,LRJ)
      !call PRODAB(3,JPEL,IWDL,IWDR,JWL,JWR,-WL,JPER)
      !call PRODAB_1(3,JPEL,IWDL,IWDR,JWL,JWR,-WL2,JPER,LIST2,LIST3)
      call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,-WL0,JPER,LIST0)
      if (LIST1 /= 0) call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,-WL1,JPER,LIST1)

    end do
  end do
end do

if (JPAD /= JPADL) return
if (JWL >= JWR) return

do LRI=NORB_FRZ+1,NORB_DZ
  LMI = LSM_INN(LRI)
  do LRJ=LRI+1,NORB_DZ               !BBS_TMP
    LMJ = LSM_INN(LRJ)
    LMIJ = Mul(LMI,LMJ)
    if (JML /= LMIJ) cycle
    VLOP0 = W0*W0_T1T1(2)
    VLOP1 = W1*W1_T1T1(2)
    !-------------------------------------------------------------------
    ! lyb
    IWDL = JUST(LRI,LRJ)
    IWDR = IWDL

    ! T1T1(12-2)  (11)Drl(11)-
    !LRI,LRA
    if (LINE == 26) call COMP_LOOP_G(9,LRI,0,0,LRA,VLOP0,VLOP1,WL0,LIST0,WL1,LIST1)
    !LRK,LRS,LRA
    if (LINE == 28) call COMP_LOOP_G(12,LRI,0,LRS,LRA,VLOP0,VLOP1,WL0,LIST0,WL1,LIST1)
    !LRK,LRS,LRA
    if (LINE == 29) call COMP_LOOP_G(11,LRI,0,LRS,LRA,VLOP0,VLOP1,WL0,LIST0,WL1,LIST1)
    !call PRODAB_1(3,JPEL,IWDL,IWDR,JWL,JWR,WL2,JPER,LIST2,LIST3)
    call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,WL0,JPER,LIST0)
    if (LIST1 /= 0) call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,WL1,JPER,LIST1)

    ! T1T1(12-2)  Drl(11)-C"(11)-
    !LRJ,LRA
    if (LINE == 26) call COMP_LOOP_G(9,LRJ,0,0,LRA,VLOP0,VLOP1,WL0,LIST0,WL1,LIST1)
    !LRJ,LRS,LRA
    if (LINE == 28) call COMP_LOOP_G(12,LRJ,0,LRS,LRA,VLOP0,VLOP1,WL0,LIST0,WL1,LIST1)
    !LRJ,LRS,LRA
    if (LINE == 29) call COMP_LOOP_G(11,LRJ,0,LRS,LRA,VLOP0,VLOP1,WL0,LIST0,WL1,LIST1)
    !WL = WL+WLTMP
    !call PRODAB_1(3,JPEL,IWDL,IWDR,JWL,JWR,WL2,JPER,LIST2,LIST3)
    call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,WL0,JPER,LIST0)
    if (LIST1 /= 0) call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,WL1,JPER,LIST1)

    ! T1T1(12-3)  (11)(11)Drl(33)-
    ! T1T1(12-3)  (11)Drl(33)-C"(11)-
    ! T1T1(12-3)  Drl(33)-C"(11)-C"(11)-
    do LRK=1,NORB_DZ
      if (LRK == LRI) cycle
      if (LRK == LRJ) cycle
      VLOP0 = W0*W0_T1T1(3)
      VLOP1 = Zero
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
    !IWDL = JUST(LRI,LRJ)
    !IWDR = IWDL
    !call PRODAB(3,JPEL,IWDL,IWDR,JWL,JWR,WL,JPER)
  end do
end do

end subroutine TTTT_HEAD_DBL_TAIL_ACT_G
