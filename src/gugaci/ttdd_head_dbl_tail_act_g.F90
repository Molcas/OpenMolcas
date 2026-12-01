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

subroutine TTDD_HEAD_DBL_TAIL_ACT_G(LRA,LPCOE)
!**********************************************
!     LRA, ....partial loop.......
!**********************************************

use gugaci_global, only: jml, jmr, jpel, jper, jud, just, jwl, jwr, lsm_inn, norb_dz, norb_frz, norb_inn, w0, w0_t1d1, w1, w1_t1d1
use Symmetry_Info, only: Mul
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: lra, lpcoe(norb_dz+1:norb_inn)
integer(kind=iwp) :: iwdl, iwdr, jmlr, kcoe, lmd, lmi, lmij, lmj, lr, lrd, lri, lrj, lrk, ni, nocc, nxo
real(kind=wp) :: tcoe, vlop0, vlop1, w0td1, w0td2, w0td3, w0td4, w0td5, w1td2, w1td3, wl

JMLR = Mul(JML,JMR)
! T1D1(15-1) (11)A&(13)
! T1D1(15-1) A&(13)C'(11)
! T1D1(15-5) (11)D&&l(33)B^l(13)
do LRI=NORB_FRZ+1,NORB_DZ
  LMI = LSM_INN(LRI)
  if (LMI /= JMLR) cycle
  W0TD1 = W0_T1D1(1)
  W0TD4 = W0_T1D1(4)
  W0TD5 = W0_T1D1(5)
  NI = mod(NORB_DZ-LRI,2)
  if (NI == 1) then
    W0TD1 = -W0TD1
    W0TD4 = -W0TD4
    W0TD5 = -W0TD5
  end if
  ! T1D1(15-2) A&(13)C'(11)
  do LRD=LRI+1,NORB_DZ
    LMD = LSM_INN(LRD)
    if (LMD /= JMR) cycle
    IWDL = JUST(LRI,LRD)
    IWDR = JUD(LRD)
    VLOP0 = -W0*W0TD1
    !LIST = LIST3(LRI,LRA,LRI)
    !WL = VOINT(LRI,LRA)+VINT_CI(LIST)             !310,act_coe,610,
    WL = VLOP0
    call PRODAB_1(3,JPEL,IWDL,IWDR,JWL,JWR,WL,JPER,LRI,LRA)
    call TRANS_IJKL_INTPOS(LRA,LRI,LRI,LRI,NXO)
    call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,WL,JPER,NXO)

    !LIST = LIST3(LRI,LRA,LRD)
    !WL = WL+VINT_CI(LIST+1)                          !310 C'(22) CO
    WL = VLOP0
    call TRANS_IJKL_INTPOS(LRA,LRI,LRD,LRD,NXO)
    call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,WL,JPER,NXO)

    do LR=LRI+1,NORB_DZ
      if (LR == LRD) cycle
      !LIST = LIST3(LRI,LRA,LR)
      !WL = WL+2*VINT_CI(LIST+1)-VINT_CI(LIST)       !310:NEOC=2,COE
      WL = 2*VLOP0
      call TRANS_IJKL_INTPOS(LRA,LRI,LR,LR,NXO)
      call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,WL,JPER,NXO)
      WL = -VLOP0
      call TRANS_IJKL_INTPOS(LRA,LR,LRI,LR,NXO)
      call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,WL,JPER,NXO)

    end do
    do LRK=norb_dz+1,LRA
      !LIST = LIST3(LRI,LRA,LRK)
      KCOE = LPCOE(LRK)
      call NEOC(KCOE,NOCC,TCOE)
      !WL = WL+NOCC*(VINT_CI(LIST+1)+TCOE*VINT_CI(LIST))
      WL = VLOP0*NOCC
      call TRANS_IJKL_INTPOS(LRA,LRI,LRK,LRK,NXO)
      call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,WL,JPER,NXO)
      WL = VLOP0*NOCC*TCOE
      call TRANS_IJKL_INTPOS(LRA,LRK,LRI,LRK,NXO)
      call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,WL,JPER,NXO)

    end do
    !WL = WL*VLOP0
    ! T1D1(15-5) D&rl(33)B^l(13)C'(11)
    VLOP0 = -W0*W0TD5
    do LRK=1,LRI-1
      !LIST = LIST3(LRI,LRA,LRK)
      !WL = WL-VLOP0*(2*VINT_CI(LIST+1)-vint_ci(LIST))
      WL = -2*VLOP0
      call TRANS_IJKL_INTPOS(LRA,LRI,LRK,LRK,NXO)
      call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,WL,JPER,NXO)
      WL = VLOP0
      call TRANS_IJKL_INTPOS(LRA,LRK,LRI,LRK,NXO)
      call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,WL,JPER,NXO)

    end do
    !call PRODAB(3,JPEL,IWDL,IWDR,JWL,JWR,WL,JPER)
  end do
  !---------------------------------------------------------------------
  do LRD=NORB_FRZ+1,LRI-1
    LMD = LSM_INN(LRD)
    if (LMD /= JMR) cycle
    IWDL = JUST(LRD,LRI)
    IWDR = JUD(LRD)
    ! T1D1(15-1) (11)A&(13)
    VLOP0 = W0*W0TD1
    !LIST = LIST3(LRI,LRA,LRI)
    !WL = VLOP0*(VOINT(LRI,LRA)+VINT_CI(LIST))             !310,act_
    WL = VLOP0
    call PRODAB_1(3,JPEL,IWDL,IWDR,JWL,JWR,WL,JPER,LRI,LRA)
    call TRANS_IJKL_INTPOS(LRA,LRI,LRI,LRI,NXO)
    call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,WL,JPER,NXO)

    do LR=LRI+1,NORB_DZ
      !LIST = LIST3(LRI,LRA,LR)
      !WL = WL+VLOP0*(2*VINT_CI(LIST+1)-VINT_CI(LIST)) !  310:NEOC=2
      WL = 2*VLOP0
      call TRANS_IJKL_INTPOS(LRA,LRI,LR,LR,NXO)
      call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,WL,JPER,NXO)
      WL = -VLOP0
      call TRANS_IJKL_INTPOS(LRA,LR,LRI,LR,NXO)
      call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,WL,JPER,NXO)

    end do
    do LRK=norb_dz+1,LRA
      !LIST = LIST3(LRI,LRA,LRK)
      KCOE = LPCOE(LRK)
      call NEOC(KCOE,NOCC,TCOE)
      !WL = WL+VLOP0*NOCC*(VINT_CI(LIST+1)+TCOE*VINT_CI(LIST))
      WL = VLOP0*NOCC
      call TRANS_IJKL_INTPOS(LRA,LRI,LRK,LRK,NXO)
      call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,WL,JPER,NXO)
      WL = VLOP0*NOCC*TCOE
      call TRANS_IJKL_INTPOS(LRA,LRK,LRI,LRK,NXO)
      call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,WL,JPER,NXO)

    end do
    !WL = WL*VLOP0
    ! T1D1(15-4) D&r&l(11)B^l(13)
    VLOP0 = W0*W0TD4
    VLOP1 = W1*W0TD4
    !LIST = LIST3(LRI,LRA,LRD)
    !WL = WL+(VLOP0-VLOP1)*vint_ci(LIST)-2*VLOP0*VINT_CI(LIST+1)
    WL = VLOP0-VLOP1
    call TRANS_IJKL_INTPOS(LRA,LRD,LRI,LRD,NXO)
    call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,WL,JPER,NXO)
    WL = -2*VLOP0
    call TRANS_IJKL_INTPOS(LRA,LRI,LRD,LRD,NXO)
    call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,WL,JPER,NXO)

    ! T1D1(15-5) D&rl(33)C"(11)B^l(13)
    VLOP0 = W0*W0TD5
    do LRK=1,LRI-1
      if (LRK == LRD) cycle
      !LIST = LIST3(LRI,LRA,LRK)
      !WL = WL+VLOP0*(vint_ci(LIST)-2*VINT_CI(LIST+1))      !4.3
      WL = -2*VLOP0
      call TRANS_IJKL_INTPOS(LRA,LRI,LRK,LRK,NXO)
      call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,WL,JPER,NXO)
      WL = VLOP0
      call TRANS_IJKL_INTPOS(LRA,LRK,LRI,LRK,NXO)
      call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,WL,JPER,NXO)

    end do
    !call PRODAB(3,JPEL,IWDL,IWDR,JWL,JWR,WL,JPER)
  end do
end do
do LRI=NORB_FRZ+1,NORB_DZ-1
  LMI = LSM_INN(LRI)
  do LRJ=LRI+1,NORB_DZ
    LMJ = LSM_INN(LRJ)
    LMIJ = Mul(LMI,LMJ)
    if (LMIJ /= JML) cycle
    IWDL = JUST(LRI,LRJ)

    ! T1D1(15-2) A&(13)B&r(13)B^r(31)
    do LRD=LRJ+1,NORB_DZ
      LMD = LSM_INN(LRD)
      if (LMD /= JMR) cycle
      W0TD2 = W0_T1D1(2)
      W1TD2 = W1_T1D1(2)
      NI = mod(LRJ-LRI+NORB_DZ-LRD,2)
      if (NI == 0) W0TD2 = -W0TD2
      if (NI == 0) W1TD2 = -W1TD2

      IWDR = JUD(LRD)
      VLOP0 = W0*W0TD2
      VLOP1 = W1*W1TD2
      !LIST = LIST4(LRI,LRJ,LRD,LRA)
      !WL = VLOP0*(vint_ci(LIST+2)+vint_ci(LIST))-VLOP1*(vint_ci(LIST+2)-vint_ci(LIST))  !1.3
      WL = VLOP0-VLOP1
      call TRANS_IJKL_INTPOS(LRA,LRI,LRJ,LRD,NXO)
      call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,WL,JPER,NXO)
      WL = VLOP0+VLOP1
      call TRANS_IJKL_INTPOS(LRA,LRJ,LRD,LRI,NXO)
      call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,WL,JPER,NXO)

      !call PRODAB(3,JPEL,IWDL,IWDR,JWL,JWR,WL,JPER)
    end do
    ! T1D1(15-3) A&(13)B&l(31)B^l(13)
    do LRD=LRI+1,LRJ-1
      LMD = LSM_INN(LRD)
      if (LMD /= JMR) cycle
      IWDR = JUD(LRD)
      W0TD3 = W0_T1D1(3)
      W1TD3 = W1_T1D1(3)
      NI = mod(LRD-LRI+NORB_DZ-LRJ,2)
      if (NI == 0) W0TD3 = -W0TD3
      if (NI == 0) W1TD3 = -W1TD3
      VLOP0 = W0*W0TD3                !D6-8
      VLOP1 = W1*W1TD3
      !LIST = LIST4(LRI,LRD,LRJ,LRA)
      !WL = VLOP0*(vint_ci(LIST+2)-2*vint_ci(LIST+1))-VLOP1*vint_ci(LIST+2)      !1.2
      WL = VLOP0-VLOP1
      call TRANS_IJKL_INTPOS(LRA,LRI,LRD,LRJ,NXO)
      call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,WL,JPER,NXO)
      WL = -2*VLOP0
      call TRANS_IJKL_INTPOS(LRA,LRJ,LRD,LRI,NXO)
      call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,WL,JPER,NXO)

      !call PRODAB(3,JPEL,IWDL,IWDR,JWL,JWR,WL,JPER)
    end do
  end do
end do

end subroutine TTDD_HEAD_DBL_TAIL_ACT_G
