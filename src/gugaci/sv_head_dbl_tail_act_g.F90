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

subroutine SV_HEAD_DBL_TAIL_ACT_G(LRA)

use gugaci_global, only: jb_sys, jml, jpel, jper, just, jwl, jwr, line, lrs, lsm_inn, norb_dz, norb_frz, w0, w0_sv, w1, w1_sv
use Symmetry_Info, only: Mul
use Constants, only: Zero
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: lra
integer(kind=iwp) :: iwdl, iwdr, list0, list1, lmi, lmij, lmj, lri, lrj, ni
real(kind=wp) :: vlop0, vlop1, w0sv1, w0sv2, w1sv1, w1sv2, wl0, wl1

! SV(10-1) Ar(13)-Br(23)-
! SV(10-2) Ar(23)-Br(13)-
! SV(10-3) Drr(03)-
IWDR = 0
do LRI=NORB_FRZ+1,NORB_DZ
  LMI = LSM_INN(LRI)
  do LRJ=LRI,NORB_DZ
    LMJ = LSM_INN(LRJ)
    LMIJ = Mul(LMI,LMJ)
    if (LMIJ /= JML) cycle
    W0SV1 = W0_SV(1)
    W1SV1 = W1_SV(1)
    W0SV2 = W0_SV(2)
    W1SV2 = W1_SV(2)
    NI = mod(LRJ-LRI,2)
    if (NI == 0) then
      W0SV1 = -W0SV1
      W1SV1 = -W1SV1
      W0SV2 = -W0SV2
      W1SV2 = -W1SV2
    end if
    IWDL = JUST(LRI,LRJ)
    if (LRI == LRJ) then
      VLOP0 = W0*W0_SV(3)            !D10-3
      VLOP1 = Zero
      !WL = VLOP0*VOINT(LRA,LRI)/2
      !LRI,LRA
      if (LINE == 25) call COMP_LOOP_G(8,LRI,0,0,LRA,VLOP0,VLOP1,WL0,LIST0,WL1,LIST1)
      ! wyb if (LINE == 25) call COMP_LOOP_G(8,LRI,LRG,LRS,LRA,VLOP0,VLOP1,WL)
      !LRI,LRS,LRA
      if (LINE == 27) call COMP_LOOP_G(10,LRI,0,LRS,LRA,VLOP0,VLOP1,WL0,LIST0,WL1,LIST1)
      ! wyb if (LINE == 27) call COMP_LOOP_G(10,LRI,LRS,LRA,LRA,VLOP0,VLOP1,WL)
      !call PRODAB(3,JPEL,IWDL,IWDR,JWL,JWR,WL,JPER)
      !call PRODAB_1(3,JPEL,IWDL,IWDR,JWL,JWR,WL2,JPER,LIST2,LIST3)
      call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,WL0,JPER,LIST0)
      if (LIST1 /= 0) call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,WL1,JPER,LIST1)

    else
      VLOP0 = W0*W0SV2             !D10-2
      VLOP1 = W1*W1SV2
      !LIST = LIST3(LRI,LRJ,LRA)
      !WL = (VLOP0+VLOP1)*vint_ci(LIST)        !2.1          !!!!!
      !LRI,LRJ,LRA
      if (LINE == 25) call COMP_LOOP_G(3,LRI,LRJ,LRS,LRA,VLOP0,VLOP1,WL0,LIST0,WL1,LIST1)
      !LRI,LRJ,LRS,LRA
      if (LINE == 27) call COMP_LOOP_G(4,LRI,LRJ,LRS,LRA,VLOP0,VLOP1,WL0,LIST0,WL1,LIST1)
      !call PRODAB(3,JPEL,IWDL,IWDR,JWL,JWR,WL,JPER)
      !call PRODAB_1(3,JPEL,IWDL,IWDR,JWL,JWR,WL2,JPER,LIST2,LIST3)
      call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,WL0,JPER,LIST0)
      if (LIST1 /= 0) call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,WL1,JPER,LIST1)

      if (JB_SYS > 0) then
        IWDL = JUST(LRJ,LRI)
        VLOP0 = W0*W0SV1
        VLOP1 = W1*W1SV1
        !LIST = LIST3(LRI,LRJ,LRA)
        !WL = (VLOP0+VLOP1)*vint_ci(LIST)        !2.1          !!!!!
        !LRI,LRJ,LRA
        if (LINE == 25) call COMP_LOOP_G(3,LRI,LRJ,LRS,LRA,VLOP0,VLOP1,WL0,LIST0,WL1,LIST1)
        !LRI,LRJ,LRS,LRA
        if (LINE == 27) call COMP_LOOP_G(4,LRI,LRJ,LRS,LRA,VLOP0,VLOP1,WL0,LIST0,WL1,LIST1)
        !call PRODAB(3,JPEL,IWDL,IWDR,JWL,JWR,WL,JPER)
        !call PRODAB_1(3,JPEL,IWDL,IWDR,JWL,JWR,WL2,JPER,LIST2,LIST3)
        call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,WL0,JPER,LIST0)
        if (LIST1 /= 0) call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,WL1,JPER,LIST1)

      end if
    end if
  end do
end do

end subroutine SV_HEAD_DBL_TAIL_ACT_G
