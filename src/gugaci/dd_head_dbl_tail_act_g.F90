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

subroutine DD_HEAD_DBL_TAIL_ACT_G(LRA)

use gugaci_global, only: jml, jmr, jpel, jper, jud, jwl, jwr, line, lrs, lsm_inn, norb_dz, norb_frz, w0, w0_dd, w1, w1_dd
use Constants, only: Zero
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: lra
integer(kind=iwp) :: imil, imir, iwdl, iwdr, list0, list1, lril, lrir, lrk, ni
real(kind=wp) :: vlop0, vlop1, w0dd1, w1dd1, wl0, wl1

! DD(19-1) Ar(23)-Bl(32)-
! DD(19-2) Drl(22)-
! DD(19-3) Drl(33)-
! DD(19-3) Drl(33)-C"(22)-
do LRIL=NORB_FRZ+1,NORB_DZ
  IMIL = LSM_INN(LRIL)
  if (IMIL /= JML) cycle
  IWDL = JUD(LRIL)
  do LRIR=LRIL,NORB_DZ
    IMIR = LSM_INN(LRIR)
    if (IMIR /= JMR) cycle
    IWDR = JUD(LRIR)

    W0DD1 = W0_DD(1)
    W1DD1 = W1_DD(1)
    NI = mod(LRIR-LRIL,2)
    if (NI == 0) then
      W0DD1 = -W0DD1
      W1DD1 = -W1DD1
    end if

    if ((LRIL == LRIR) .and. (JWL < JWR)) then
      ! DD(19-2) Drl(22)-
      VLOP0 = W0*W0_DD(2)
      VLOP1 = W1*W1_DD(2)
      !LRIL,LRA
      if (LINE == 26) call COMP_LOOP_G(9,LRIL,0,0,LRA,VLOP0,VLOP1,WL0,LIST0,WL1,LIST1)
      !LRIL,LRS,LRA
      if (LINE == 28) call COMP_LOOP_G(12,LRIL,0,LRS,LRA,VLOP0,VLOP1,WL0,LIST0,WL1,LIST1)
      !LRIL,LRS,LRA
      if (LINE == 29) call COMP_LOOP_G(11,LRIL,0,LRS,LRA,VLOP0,VLOP1,WL0,LIST0,WL1,LIST1)
      !call PRODAB_1(3,JPEL,IWDL,IWDR,JWL,JWR,WL2,JPER,LIST2,LIST3)
      call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,WL0,JPER,LIST0)
      if (LIST1 /= 0) call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,WL1,JPER,LIST1)

      !WL = (VLOP0-VLOP1)*VOINT(LRA,LRIL)
      !call PRODAB(3,JPEL,IWDL,IWDR,JWL,JWR,WL,JPER)
      ! DD(19-3) Drl(33)-
      VLOP0 = W0*W0_DD(3)
      VLOP1 = Zero
      do LRK=1,NORB_DZ
        if (LRK == LRIL) cycle
        !LIST = LIST3(LRS,LRA,LRK)
        !LRK,LRA
        if (LINE == 26) call COMP_LOOP_G(9,LRK,0,0,LRA,VLOP0,VLOP1,WL0,LIST0,WL1,LIST1)     !WYB
        !LRK,LRS,LRA
        if (LINE == 28) call COMP_LOOP_G(12,LRK,0,LRS,LRA,VLOP0,VLOP1,WL0,LIST0,WL1,LIST1)   !WYB
        !LRK,LRS,LRA
        if (LINE == 29) call COMP_LOOP_G(11,LRK,0,LRS,LRA,VLOP0,VLOP1,WL0,LIST0,WL1,LIST1)   !WYB
        !call PRODAB_1(3,JPEL,IWDL,IWDR,JWL,JWR,WL2,JPER,LIST2,LIST3)
        call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,WL0,JPER,LIST0)
        if (LIST1 /= 0) call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,WL1,JPER,LIST1)
        !WL = WL+VLOP0*VOINT(LRK,LRA)
        !WL = WLTMP+WL
      end do
      !call PRODAB(3,JPEL,IWDL,IWDR,JWL,JWR,WL,JPER)
    end if
    if (LRIL /= LRIR) then
      ! DD(19-1) Ar(23)-Bl(32)-
      VLOP0 = W0*W0DD1
      VLOP1 = W1*W1DD1
      !LRIL,LRIR,LRA
      if (LINE == 26) call COMP_LOOP_G(5,LRIL,LRIR,LRS,LRA,VLOP0,VLOP1,WL0,LIST0,WL1,LIST1)
      !LRIL,LRIR,LRS,LRA
      if (LINE == 28) call COMP_LOOP_G(7,LRIL,LRIR,LRS,LRA,VLOP0,VLOP1,WL0,LIST0,WL1,LIST1)
      !LRIL,LRIR,LRS,LRA
      if (LINE == 29) call COMP_LOOP_G(6,LRIL,LRIR,LRS,LRA,VLOP0,VLOP1,WL0,LIST0,WL1,LIST1)
      !LIST = LIST4(LRIL,LRIR,LRS,LRA)
      !WL = VLOP0*(vint_ci(LIST)-2*vint_ci(LIST+1))-VLOP1*vint_ci(LIST) !1.1       !!!!!
      !call PRODAB(3,JPEL,IWDL,IWDR,JWL,JWR,WL,JPER)
      !call PRODAB_1(3,JPEL,IWDL,IWDR,JWL,JWR,WL2,JPER,LIST2,LIST3)
      call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,WL0,JPER,LIST0)
      if (LIST1 /= 0) call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,WL1,JPER,LIST1)

    end if
  end do
end do

end subroutine DD_HEAD_DBL_TAIL_ACT_G
