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

subroutine DDDD_HEAD_DBL_TAIL_ACT_G(LRA)

use gugaci_global, only: jml, jmr, jpel, jper, jud, jwl, jwr, line, lrs, lsm_inn, norb_dz, norb_frz, w0, w0_d1d1, w1, w1_d1d1
use Constants, only: Zero
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: lra
integer(kind=iwp) :: imil, imir, iwdl, iwdr, list0, list1, lril, lrir, lrk, ni
real(kind=wp) :: vlop0, vlop1, w0dd1, w1dd1, wl0, wl1

! D1D1(20-1) Ar(13)-BL(31)-
! D1D1(20-1) Drl(11)-
! D1D1(20-1) Drl(33)-
! D1D1(20-1) Drl(33)-C"(11)-
do LRIL=NORB_FRZ+1,NORB_DZ
  IMIL = LSM_INN(LRIL)
  if (IMIL /= JML) cycle
  IWDL = JUD(LRIL)
  do LRIR=LRIL,NORB_DZ
    IMIR = LSM_INN(LRIR)
    if (IMIR /= JMR) cycle
    W0DD1 = W0_D1D1(1)
    W1DD1 = W1_D1D1(1)
    NI = mod(LRIR-LRIL,2)
    if (NI == 0) then
      W0DD1 = -W0DD1
      W1DD1 = -W1DD1
    end if
    IWDR = JUD(LRIR)
    if ((LRIL == LRIR) .and. (JWL < JWR)) then
      ! D1D1(20-1) Drl(11)-
      VLOP0 = W0*W0_D1D1(2)
      VLOP1 = W1*W1_D1D1(2)
      !LRIL,LRA
      if (LINE == 26) call COMP_LOOP_G(9,LRIL,0,0,LRA,VLOP0,VLOP1,WL0,LIST0,WL1,LIST1)
      !LRIL,LRS,LRA
      if (LINE == 28) call COMP_LOOP_G(12,LRIL,0,LRS,LRA,VLOP0,VLOP1,WL0,LIST0,WL1,LIST1)
      !LRIL,LRS,LRA
      if (LINE == 29) call COMP_LOOP_G(11,LRIL,0,LRS,LRA,VLOP0,VLOP1,WL0,LIST0,WL1,LIST1)
      !call PRODAB_1(3,JPEL,IWDL,IWDR,JWL,JWR,WL2,JPER,LIST2,LIST3)
      call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,WL0,JPER,LIST0)
      if (LIST1 /= 0) call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,WL1,JPER,LIST1)

      ! D1D1(20-1) Drl(33)-
      ! D1D1(20-1) Drl(33)-C"(11)-
      VLOP0 = W0*W0_D1D1(3)
      VLOP1 = Zero
      do LRK=1,NORB_DZ
        if (LRK == LRIL) cycle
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
    end if
    if (LRIL /= LRIR) then
      ! D1D1(20-1) Ar(13)-BL(31)-
      VLOP0 = W0*W0DD1
      VLOP1 = W1*W1DD1
      !LRIL,LRIR,LRA
      if (LINE == 26) call COMP_LOOP_G(5,LRIL,LRIR,LRS,LRA,VLOP0,VLOP1,WL0,LIST0,WL1,LIST1)
      !LRIL,LRIR,LRS,LRA
      if (LINE == 28) call COMP_LOOP_G(7,LRIL,LRIR,LRS,LRA,VLOP0,VLOP1,WL0,LIST0,WL1,LIST1)
      !LRIL,LRIR,LRS,LRA
      if (LINE == 29) call COMP_LOOP_G(6,LRIL,LRIR,LRS,LRA,VLOP0,VLOP1,WL0,LIST0,WL1,LIST1)
      !LIST = LIST3(LRIL,LRIR,LRA)
      !WL = (VLOP0-VLOP1)*vint_ci(LIST)-2*VLOP0*vint_ci(LIST+1)   !2
      !call PRODAB(3,JPEL,IWDL,IWDR,JWL,JWR,WL,JPER)
      !call PRODAB_1(3,JPEL,IWDL,IWDR,JWL,JWR,WL2,JPER,LIST2,LIST3)
      call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,WL0,JPER,LIST0)
      if (LIST1 /= 0) call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,WL1,JPER,LIST1)

    end if
  end do
end do

end subroutine DDDD_HEAD_DBL_TAIL_ACT_G
