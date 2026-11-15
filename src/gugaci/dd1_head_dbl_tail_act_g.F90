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

subroutine DD1_HEAD_DBL_TAIL_ACT_G(LRA)

use gugaci_global, only: jml, jmr, jpel, jper, jud, jwl, jwr, line, lrs, lsm_inn, norb_dz, norb_frz, w1, w1_dd1
use Constants, only: Zero
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: lra
integer(kind=iwp) :: iwdl, iwdr, list0, list1, lmi, lmj, lri, lrj, ni
real(kind=wp) :: vlop0, vlop1, wl0, wl1

do LRI=NORB_FRZ+1,NORB_DZ
  LMI = LSM_INN(LRI)
  IWDL = JUD(LRI)
  do LRJ=LRI+1,NORB_DZ
    ! DD1(21) Ar(23)-Bl(31)-
    LMJ = LSM_INN(LRJ)
    if ((JML /= LMI) .or. (JMR /= LMJ)) cycle
    VLOP1 = W1*W1_DD1
    VLOP0 = Zero
    NI = mod(LRJ-LRI,2)
    if (NI == 0) VLOP1 = -VLOP1

    !LRI,LRJ,LRA
    if (LINE == 26) call COMP_LOOP_G(5,LRI,LRJ,LRS,LRA,VLOP0,VLOP1,WL0,LIST0,WL1,LIST1)
    !LRIL,LRJ,LRS,LRA
    if (LINE == 28) call COMP_LOOP_G(7,LRI,LRJ,LRS,LRA,VLOP0,VLOP1,WL0,LIST0,WL1,LIST1)
    !LRI,LRJ,LRS,LRA
    if (LINE == 29) call COMP_LOOP_G(6,LRI,LRJ,LRS,LRA,VLOP0,VLOP1,WL0,LIST0,WL1,LIST1)
    !LIST = LIST3(LRI,LRJ,LRA)
    !WL = -VLOP1*VINT_CI(LIST)
    IWDR = JUD(LRJ)
    !call PRODAB(3,JPEL,IWDL,IWDR,JWL,JWR,WL,JPER)
    !call PRODAB_1(3,JPEL,IWDL,IWDR,JWL,JWR,WL2,JPER,LIST2,LIST3)
    call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,WL0,JPER,LIST0)
    if (LIST1 /= 0) call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,WL1,JPER,LIST1)

  end do
end do

end subroutine DD1_HEAD_DBL_TAIL_ACT_G
