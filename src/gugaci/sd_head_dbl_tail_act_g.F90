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

subroutine SD_HEAD_DBL_TAIL_ACT_G(LRA,LPCOE)
!**********************************************
!     LRA, ....partial loop.......
!**********************************************

use gugaci_global, only: jb_sys, jml, jmr, jpel, jper, jud, just, jwl, jwr, lsm_inn, norb_dz, norb_frz, norb_inn, w0, w0_sd, w1, &
                         w1_sd
use Symmetry_Info, only: Mul
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: lra, lpcoe(norb_dz+1:norb_inn)
integer(kind=iwp) :: iwdl, iwdl1, iwdr, jmlr, kcoe, lmd, lmi, lmij, lmj, lr, lrd, lri, lrj, lrk, ni, nocc, nxo
real(kind=wp) :: tcoe, vlop0, vlop1, w0sd1, w0sd11, w0sd12, w0sd14, w0sd15, w0sd16, w0sd2, w0sd3, w0sd4, w0sd5, w0sd6, w0sd7, &
                 w0sd8, w0sd9, w1sd10, w1sd11, w1sd2, w1sd5, w1sd6, w1sd7, w1sd8, wl

JMLR = Mul(JML,JMR)
! SD(6-1) A&r(02)-
! SD(6-2) C(22)A&r(13)-
! SD(6-4) A&r(23)C'(12)-
! SD(6-5) A&r(23)B&r(13)B^r(32)
! SD(6-8) A&r(23)B&l(32)B^l(13)
! SD(6-9) D&r&r(03)B^r(32)
! SD(6-11) D&r&l(22)B^l(13)
! SD(6-12) D&r&l(33)B^l(02)
! SD(6-13) (22)D&r&l(33)B^l(13)
! SD(6-14) D&r&l(33)C"(22)B^l(13)
! SD(6-16) D&r&l(33)B^l(23)C'(12)

! SD(6-3) A&r(13)C'(22)-
! SD(6-6) A&r(13)B&r(23)B^r(32)
! SD(6-7) A&r(13)B&l(32)B^l(23)
! SD(6-10) D&r&l(12)B^l(23)
! SD(6-15) D&r&l(33)B^l(13)C'(22)

if (JML == 1) then

  !SD(6-1) A&r(02)-
  do LRI=NORB_FRZ+1,NORB_DZ
    LMI = LSM_INN(LRI)
    IWDL = JUST(LRI,LRI)
    W0SD1 = W0_SD(1)
    W0SD12 = W0_SD(12)
    NI = mod(NORB_DZ-LRI,2)
    if (NI == 1) then
      W0SD1 = -W0SD1
      W0SD12 = -W0SD12
    end if
    if (LMI == JMLR) then
      IWDR = JUD(LRI)
      VLOP0 = W0*W0SD1
      !WL = VLOP0*VOINT(LRI,LRA)
      WL = VLOP0
      call PRODAB_1(3,JPEL,IWDL,IWDR,JWL,JWR,WL,JPER,LRI,LRA)

      do LR=LRI+1,NORB_DZ
        !LIST = LIST3(LRI,LRA,LR)
        !WL = WL+VLOP0*(2*VINT_CI(LIST+1)-VINT_CI(LIST))  ! 310:NEOC=2
        WL = VLOP0*2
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
      ! SD(6-12) D&rl(33)B^l(02)
      VLOP0 = W0*W0SD12
      do LRK=1,LRI-1
        !LIST = LIST3(LRI,LRA,LRK)
        !WL = WL+VLOP0*(vint_ci(LIST)-2*VINT_CI(LIST+1))
        WL = VLOP0
        call TRANS_IJKL_INTPOS(LRA,LRK,LRI,LRK,NXO)
        call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,WL,JPER,NXO)
        WL = -VLOP0*2
        call TRANS_IJKL_INTPOS(LRA,LRI,LRK,LRK,NXO)
        call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,WL,JPER,NXO)

      end do
      !call PRODAB(3,JPEL,IWDL,IWDR,JWL,JWR,WL,JPER)
    end if

    ! SD(6-9) D&r&r(03)B^r(32)
    do LRD=LRI+1,NORB_DZ
      LMD = LSM_INN(LRD)
      if (LMD /= JMR) cycle
      W0SD9 = W0_SD(9)
      NI = mod(NORB_DZ-LRD,2)
      if (NI == 1) W0SD9 = -W0SD9
      IWDR = JUD(LRD)
      VLOP0 = W0*W0SD9
      !LIST = LIST3(LRD,LRA,LRI)
      !WL = VINT_CI(LIST)*VLOP0
      WL = VLOP0
      call TRANS_IJKL_INTPOS(LRA,LRI,LRD,LRI,NXO)
      call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,WL,JPER,NXO)
    end do
  end do

end if

do LRI=NORB_FRZ+1,NORB_DZ
  LMI = LSM_INN(LRI)
  do LRJ=LRI+1,NORB_DZ
    LMJ = LSM_INN(LRJ)
    LMIJ = Mul(LMI,LMJ)
    if (LMIJ /= JML) cycle
    W0SD2 = W0_SD(2)
    W1SD2 = W1_SD(2)
    W0SD11 = W0_SD(11)
    W1SD11 = W1_SD(11)
    W0SD14 = W0_SD(14)
    NI = mod(NORB_DZ-LRJ,2)
    if (NI == 1) then
      W0SD2 = -W0SD2
      W1SD2 = -W1SD2
      W0SD11 = -W0SD11
      W1SD11 = -W1SD11
      W0SD14 = -W0SD14
    end if
    IWDL = JUST(LRI,LRJ)
    IWDL1 = JUST(LRJ,LRI)
    !*******************************************************************
    ! SD(6-2) C(22)-A&r(13)-
    if (LMI == JMR) then
      IWDR = JUD(LRI)
      VLOP0 = W0*W0SD2
      !LIST = LIST3(LRJ,LRA,LRJ)
      !WL = VLOP0*(VOINT(LRJ,LRA)+VINT_CI(LIST))          !310,act_c
      WL = VLOP0
      call TRANS_IJKL_INTPOS(LRA,LRJ,LRJ,LRJ,NXO)
      call PRODAB_1(3,JPEL,IWDL,IWDR,JWL,JWR,WL,JPER,LRJ,LRA)
      call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,WL,JPER,NXO)

      do LR=LRJ+1,NORB_DZ
        !LIST = LIST3(LRJ,LRA,LR)
        !WL = WL+VLOP0*(2*VINT_CI(LIST+1)-VINT_CI(LIST)) !  310:NEOC
        WL = VLOP0*2
        call TRANS_IJKL_INTPOS(LRA,LRJ,LR,LR,NXO)
        call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,WL,JPER,NXO)
        WL = -VLOP0
        call TRANS_IJKL_INTPOS(LRA,LR,LRJ,LR,NXO)
        call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,WL,JPER,NXO)

      end do
      do LRK=norb_dz+1,LRA
        !LIST = LIST3(LRJ,LRA,LRK)
        KCOE = LPCOE(LRK)
        call NEOC(KCOE,NOCC,TCOE)
        !WL = WL+VLOP0*NOCC*(VINT_CI(LIST+1)+TCOE*VINT_CI(LIST))
        WL = VLOP0*NOCC
        call TRANS_IJKL_INTPOS(LRA,LRJ,LRK,LRK,NXO)
        call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,WL,JPER,NXO)
        WL = VLOP0*NOCC*TCOE
        call TRANS_IJKL_INTPOS(LRA,LRK,LRJ,LRK,NXO)
        call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,WL,JPER,NXO)

      end do
      !WL = WL*VLOP0
      ! SD(6-11) D&r&l(22)B^l(13)
      VLOP0 = W0*W0SD11
      VLOP1 = W1*W1SD11
      !LIST = LIST3(LRJ,LRA,LRI)
      !WL = WL+(VLOP0-VLOP1)*vint_ci(LIST)-2*VLOP0*VINT_CI(LIST+1)
      WL = VLOP0-VLOP1
      call TRANS_IJKL_INTPOS(LRA,LRI,LRJ,LRI,NXO)
      call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,WL,JPER,NXO)
      WL = -VLOP0*2
      call TRANS_IJKL_INTPOS(LRA,LRJ,LRI,LRI,NXO)
      call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,WL,JPER,NXO)

      ! SD(6-13) (22)D&r&l(33)B^l(13)
      ! SD(6-14) D&r&l(33)C"(22)B^l(13)
      VLOP0 = W0*W0SD14
      do LRK=1,LRJ-1
        if (LRK == LRI) cycle
        !LIST = LIST3(LRJ,LRA,LRK)
        !WL = WL+VLOP0*(vint_ci(LIST)-2*VINT_CI(LIST+1))
        WL = VLOP0
        call TRANS_IJKL_INTPOS(LRA,LRK,LRJ,LRK,NXO)
        call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,WL,JPER,NXO)
        WL = -VLOP0*2
        call TRANS_IJKL_INTPOS(LRA,LRJ,LRK,LRK,NXO)
        call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,WL,JPER,NXO)

      end do
      !call PRODAB(3,JPEL,IWDL,IWDR,JWL,JWR,WL,JPER)
    end if
    if (JB_SYS > 0) then
      if (LMJ == JMR) then
        IWDR = JUD(LRJ)
        W0SD3 = W0_SD(3)
        W0SD15 = W0_SD(15)
        W1SD10 = W1_SD(10)
        NI = mod(NORB_DZ-LRI,2)
        if (NI == 0) then
          W0SD3 = -W0SD3
          W0SD15 = -W0SD15
          W1SD10 = -W1SD10
        end if
        ! SD(6-3) A&r(13)-C'(22)-
        VLOP0 = W0*W0SD3
        !LIST = LIST3(LRI,LRA,LRI)
        !WL = VOINT(LRI,LRA)+VINT_CI(LIST)
        WL = VLOP0
        call PRODAB_1(3,JPEL,IWDL1,IWDR,JWL,JWR,WL,JPER,LRI,LRA)
        call TRANS_IJKL_INTPOS(LRA,LRI,LRI,LRI,NXO)
        call PRODAB_2(3,JPEL,IWDL1,IWDR,JWL,JWR,WL,JPER,NXO)
        !LIST = LIST3(LRI,LRA,LRJ)
        !WL = WL+VINT_CI(LIST+1)-VINT_CI(LIST)   !310 C'(22)NEOC=1,COE
        WL = VLOP0
        call TRANS_IJKL_INTPOS(LRA,LRI,LRJ,LRJ,NXO)
        call PRODAB_2(3,JPEL,IWDL1,IWDR,JWL,JWR,WL,JPER,NXO)
        WL = -VLOP0
        call TRANS_IJKL_INTPOS(LRA,LRJ,LRI,LRJ,NXO)
        call PRODAB_2(3,JPEL,IWDL1,IWDR,JWL,JWR,WL,JPER,NXO)

        do LR=LRI+1,NORB_DZ
          if (LR == LRJ) cycle
          !LIST = LIST3(LRI,LRA,LR)
          !WL = WL+2*VINT_CI(LIST+1)-VINT_CI(LIST)       !310:NEOC=2,C
          WL = VLOP0*2
          call TRANS_IJKL_INTPOS(LRA,LRI,LR,LR,NXO)
          call PRODAB_2(3,JPEL,IWDL1,IWDR,JWL,JWR,WL,JPER,NXO)
          WL = -VLOP0
          call TRANS_IJKL_INTPOS(LRA,LR,LRI,LR,NXO)
          call PRODAB_2(3,JPEL,IWDL1,IWDR,JWL,JWR,WL,JPER,NXO)

        end do
        do LRK=norb_dz+1,LRA
          !LIST = LIST3(LRI,LRA,LRK)
          KCOE = LPCOE(LRK)
          call NEOC(KCOE,NOCC,TCOE)
          !WL = WL+NOCC*(VINT_CI(LIST+1)+TCOE*VINT_CI(LIST))
          WL = VLOP0*NOCC
          call TRANS_IJKL_INTPOS(LRA,LRI,LRK,LRK,NXO)
          call PRODAB_2(3,JPEL,IWDL1,IWDR,JWL,JWR,WL,JPER,NXO)
          WL = VLOP0*NOCC*TCOE
          call TRANS_IJKL_INTPOS(LRA,LRK,LRI,LRK,NXO)
          call PRODAB_2(3,JPEL,IWDL1,IWDR,JWL,JWR,WL,JPER,NXO)

        end do
        !WL = WL*VLOP0
        ! SD(6-15) D&r&l(33)B^l(13)C'(22)
        VLOP0 = W0*W0SD15
        do LRK=1,LRI-1
          !LIST = LIST3(LRI,LRA,LRK)
          !WL = WL-VLOP0*(2*VINT_CI(LIST+1)-vint_ci(LIST))
          WL = -VLOP0*2
          call TRANS_IJKL_INTPOS(LRA,LRI,LRK,LRK,NXO)
          call PRODAB_2(3,JPEL,IWDL1,IWDR,JWL,JWR,WL,JPER,NXO)
          WL = VLOP0
          call TRANS_IJKL_INTPOS(LRA,LRK,LRI,LRK,NXO)
          call PRODAB_2(3,JPEL,IWDL1,IWDR,JWL,JWR,WL,JPER,NXO)

        end do
        !call PRODAB(3,JPEL,IWDL1,IWDR,JWL,JWR,WL,JPER)
      end if
      if ((LMIJ == JML) .and. (LMI == JMR)) then
        IWDR = JUD(LRI)
        IWDL1 = JUST(LRJ,LRI)
        W1SD10 = W1_SD(10)
        if (mod(NORB_DZ-LRJ,2) == 1) W1SD10 = -W1SD10
        ! SD(6-10) D&r&l(12)B^l(23)
        VLOP1 = W1*W1SD10
        !LIST = LIST3(LRJ,LRA,LRI)
        !WL = -VLOP1*vint_ci(LIST)      !4.3
        WL = -VLOP1
        call TRANS_IJKL_INTPOS(LRA,LRI,LRJ,LRI,NXO)
        call PRODAB_2(3,JPEL,IWDL1,IWDR,JWL,JWR,WL,JPER,NXO)
      end if
    end if
    ! SD(6-4) A&r(23)-C'(12)-
    if (LMJ == JMR) then
      IWDR = JUD(LRJ)
      W0SD4 = W0_SD(4)
      W0SD16 = W0_SD(16)
      NI = mod(NORB_DZ-LRI,2)
      if (NI == 0) W0SD4 = -W0SD4
      if (NI == 0) W0SD16 = -W0SD16
      VLOP0 = W0*W0SD4
      !LIST = LIST3(LRI,LRA,LRI)
      !WL = VOINT(LRI,LRA)+VINT_CI(LIST)             !310,act_coe,61
      WL = VLOP0
      call PRODAB_1(3,JPEL,IWDL,IWDR,JWL,JWR,WL,JPER,LRI,LRA)
      call TRANS_IJKL_INTPOS(LRA,LRI,LRI,LRI,NXO)
      call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,WL,JPER,NXO)

      !LIST = LIST3(LRI,LRA,LRJ)
      !WL = WL+VINT_CI(LIST+1)-(JB_SYS+2)*VINT_CI(LIST)
      WL = VLOP0
      call TRANS_IJKL_INTPOS(LRA,LRI,LRJ,LRJ,NXO)
      call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,WL,JPER,NXO)
      WL = -VLOP0*(JB_SYS+2)
      call TRANS_IJKL_INTPOS(LRA,LRJ,LRI,LRJ,NXO)
      call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,WL,JPER,NXO)

      do LR=LRI+1,NORB_DZ
        if (LR == LRJ) cycle
        !LIST = LIST3(LRI,LRA,LR)
        !WL = WL+2*VINT_CI(LIST+1)-VINT_CI(LIST)       !310:NEOC=2,C
        WL = VLOP0*2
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
      ! SD(6-16) D&r&l(33)B^l(23)C'(12)
      VLOP0 = W0*W0SD16
      do LRK=1,LRI-1
        !LIST = LIST3(LRI,LRA,LRK)
        !WL = WL-VLOP0*(2*VINT_CI(LIST+1)-vint_ci(LIST))
        WL = -VLOP0*2
        call TRANS_IJKL_INTPOS(LRA,LRI,LRK,LRK,NXO)
        call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,WL,JPER,NXO)
        WL = VLOP0
        call TRANS_IJKL_INTPOS(LRA,LRK,LRI,LRK,NXO)
        call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,WL,JPER,NXO)

      end do
      !call PRODAB(3,JPEL,IWDL,IWDR,JWL,JWR,WL,JPER)
    end if

    ! SD(6-5) A&r(23)B&r(13)B^r(32)
    do LRD=LRJ+1,NORB_DZ
      LMD = LSM_INN(LRD)
      if (LMD /= JMR) cycle
      IWDR = JUD(LRD)
      W0SD5 = W0_SD(5)
      W1SD5 = W1_SD(5)
      NI = mod(LRJ-LRI+NORB_DZ-LRD,2)
      if (NI == 0) W0SD5 = -W0SD5
      if (NI == 0) W1SD5 = -W1SD5
      VLOP0 = W0*W0SD5
      VLOP1 = W1*W1SD5
      !LIST = LIST4(LRI,LRJ,LRD,LRA)
      !WL = (VLOP0-VLOP1)*vint_ci(LIST+2)+(VLOP0+VLOP1)*vint_ci(LIST)  !1.3
      WL = VLOP0-VLOP1
      call TRANS_IJKL_INTPOS(LRA,LRI,LRJ,LRD,NXO)
      call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,WL,JPER,NXO)
      WL = VLOP0+VLOP1
      call TRANS_IJKL_INTPOS(LRA,LRJ,LRD,LRI,NXO)
      call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,WL,JPER,NXO)

      !call PRODAB(3,JPEL,IWDL,IWDR,JWL,JWR,WL,JPER)
    end do
    if (JB_SYS > 0) then
      ! SD(6-6) A&r(13)B&r(23)B^r(32)
      do LRD=LRJ+1,NORB_DZ
        LMD = LSM_INN(LRD)
        if (LMD /= JMR) cycle
        IWDR = JUD(LRD)
        W0SD6 = W0_SD(6)
        W1SD6 = W1_SD(6)
        NI = mod(LRJ-LRI+NORB_DZ-LRD,2)
        if (NI == 0) W0SD6 = -W0SD6
        if (NI == 0) W1SD6 = -W1SD6
        VLOP0 = W0*W0SD6
        VLOP1 = W1*W1SD6
        !LIST = LIST4(LRI,LRJ,LRD,LRA)
        !WL = (VLOP0-VLOP1)*vint_ci(LIST+2)+(VLOP0+VLOP1)*vint_ci(LIST)   !1.3
        WL = VLOP0-VLOP1
        call TRANS_IJKL_INTPOS(LRA,LRI,LRJ,LRD,NXO)
        call PRODAB_2(3,JPEL,IWDL1,IWDR,JWL,JWR,WL,JPER,NXO)
        WL = VLOP0+VLOP1
        call TRANS_IJKL_INTPOS(LRA,LRJ,LRD,LRI,NXO)
        call PRODAB_2(3,JPEL,IWDL1,IWDR,JWL,JWR,WL,JPER,NXO)

        !call PRODAB(3,JPEL,IWDL1,IWDR,JWL,JWR,WL,JPER)
      end do
      ! SD(6-7) A&r(13)B&l(32)B^l(23)
      do LRD=LRI+1,LRJ-1
        LMD = LSM_INN(LRD)
        if (LMD /= JMR) cycle
        IWDR = JUD(LRD)
        W0SD7 = W0_SD(7)
        W1SD7 = W1_SD(7)
        NI = mod(LRD-LRI+NORB_DZ-LRJ,2)
        if (NI == 0) W0SD7 = -W0SD7
        if (NI == 0) W1SD7 = -W1SD7
        VLOP0 = W0*W0SD7
        VLOP1 = W1*W1SD7
        !LIST = LIST4(LRI,LRD,LRJ,LRA)
        !WL = (VLOP0-VLOP1)*vint_ci(LIST+2)-2*VLOP0*vint_ci(LIST+1)   !1.2
        WL = VLOP0-VLOP1
        call TRANS_IJKL_INTPOS(LRA,LRI,LRD,LRJ,NXO)
        call PRODAB_2(3,JPEL,IWDL1,IWDR,JWL,JWR,WL,JPER,NXO)
        WL = -2*VLOP0
        call TRANS_IJKL_INTPOS(LRA,LRJ,LRD,LRI,NXO)
        call PRODAB_2(3,JPEL,IWDL1,IWDR,JWL,JWR,WL,JPER,NXO)
        !call PRODAB(3,JPEL,IWDL1,IWDR,JWL,JWR,WL,JPER)
      end do
    end if
    ! SD(6-8) A&r(23)B&l(32)B^l(13)
    do LRD=LRI+1,LRJ-1
      LMD = LSM_INN(LRD)
      if (LMD /= JMR) cycle
      IWDR = JUD(LRD)
      W0SD8 = W0_SD(8)
      W1SD8 = W1_SD(8)
      NI = mod(LRD-LRI+NORB_DZ-LRJ,2)
      if (NI == 0) W0SD8 = -W0SD8
      if (NI == 0) W1SD8 = -W1SD8
      VLOP0 = W0*W0SD8
      VLOP1 = W1*W1SD8
      !LIST = LIST4(LRI,LRD,LRJ,LRA)
      !WL = (VLOP0-VLOP1)*vint_ci(LIST+2)-2*VLOP0*vint_ci(LIST+1)   !1.2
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

end subroutine SD_HEAD_DBL_TAIL_ACT_G
