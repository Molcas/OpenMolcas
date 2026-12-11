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

subroutine SDD_HEAD_DBL_TAIL_ACT_G(LRA,LPCOE)
!**********************************************
!     LRA, ....partial loop.......
!**********************************************

use gugaci_global, only: jb_sys, jml, jmr, jpel, jper, jud, just, jwl, jwr, lsm_inn, norb_dz, norb_frz, norb_inn, w0, w0_sd1, w1, &
                         w1_sd1
use Symmetry_Info, only: Mul
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: lra, lpcoe(norb_dz+1:norb_inn)
integer(kind=iwp) :: iwdl, iwdl1, iwdr, jmlr, kcoe, lmd, lmi, lmij, lmj, lr, lrd, lri, lrj, lrk, ni, nocc, nxo
real(kind=wp) :: tcoe, vlop0, vlop1, w0sd1, w0sd10, w0sd11, w0sd12, w0sd13, w0sd2, w0sd3, w0sd4, w0sd5, w0sd6, w0sd7, w0sd8, &
                 w0sd9, w1sd10, w1sd2, w1sd3, w1sd4, w1sd5, w1sd6, w1sd7, w1sd8, wl

JMLR = Mul(JML,JMR)
! SD1(8-1) A&r(01)-
! SD1(8-2) C(11)A&r(23)-
! SD1(8-3) A&r(13)C'(21)-
! SD1(8-4) A&r(23)C'(11)-
! SD1(8-5) A&r(13)B&r(23)B^r(31)
! SD1(8-6) A&r(23)B&r(13)B^r(31)
! SD1(8-7) A&r(13)B&l(31)B^l(23)
! SD1(8-8) A&r(23)B&l(31)B^l(13)
! SD1(8-9) D&r&r(03)B^r(31)
! SD1(8-10) D&r&l(11)B^l(23)
! SD1(8-11) D&r&l(33)B^l(01)
! SD1(8-12) D&r&l(33)B^l(23)
! SD1(8-13) D&r&l(33)C"(13)B^l(23)
! SD1(8-14) D&r&l(33)B^l(11)C'(23)
! SD1(8-15) D&r&l(33)B^l(23)C'(11)
if (JML == 1) then
  do LRI=NORB_FRZ+1,NORB_DZ
    ! SD1(8-1) A&r(01)-
    LMI = LSM_INN(LRI)
    IWDL = JUST(LRI,LRI)
    W0SD1 = W0_SD1(1)
    W0SD11 = W0_SD1(9)
    NI = mod(NORB_DZ-LRI,2)
    if (NI == 1) then
      W0SD1 = -W0SD1
      W0SD11 = -W0SD11
    end if
    if (LMI == JMLR) then
      IWDR = JUD(LRI)
      VLOP0 = W0*W0SD1
      !WL = VLOP0*VOINT(LRI,LRA)
      WL = VLOP0
      call PRODAB_1(3,JPEL,IWDL,IWDR,JWL,JWR,WL,JPER,LRI,LRA)

      do LR=LRI+1,NORB_DZ
        !LIST = LIST3(LRI,LRA,LR)
        !WL = WL+VLOP0*(2*VINT_CI(LIST+1)-VINT_CI(LIST)) !  310:NEOC=2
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
      ! SD1(8-11) D&rl(33)B^l(01)
      VLOP0 = W0*W0SD11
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

    ! SD1(8-9) D&r&r(03)B^r(31)
    do LRD=LRI+1,NORB_DZ
      LMD = LSM_INN(LRD)
      if (LMD /= JMR) cycle
      W0SD9 = W0_SD1(9)
      NI = mod(NORB_DZ-LRD,2)
      if (NI == 1) W0SD9 = -W0SD9
      IWDR = JUD(LRD)
      VLOP0 = W0*W0SD9
      !LIST = LIST3(LRD,LRA,LRI)
      !WL = VINT_CI(LIST)*VLOP0
      WL = VLOP0
      call TRANS_IJKL_INTPOS(LRA,LRI,LRD,LRI,NXO)
      call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,WL,JPER,NXO)

      !call PRODAB(3,JPEL,IWDL,IWDR,JWL,JWR,WL,JPER)
    end do
  end do
end if

do LRI=NORB_FRZ+1,NORB_DZ
  LMI = LSM_INN(LRI)
  do LRJ=LRI+1,NORB_DZ
    if (LRI == LRJ) cycle
    LMJ = LSM_INN(LRJ)
    LMIJ = Mul(LMI,LMJ)
    if (LMIJ /= JML) cycle
    W0SD2 = W0_SD1(2)
    W1SD2 = W1_SD1(2)
    W0SD3 = W0_SD1(3)
    W1SD3 = W1_SD1(3)
    W0SD4 = W0_SD1(4)
    W1SD4 = W1_SD1(4)
    W0SD10 = W0_SD1(10)
    W1SD10 = W1_SD1(10)
    W0SD11 = W0_SD1(11)
    W0SD12 = W0_SD1(12)
    W0SD13 = W0_SD1(13)
    NI = mod(NORB_DZ-LRJ,2)
    if (NI == 1) then
      W0SD2 = -W0SD2
      W1SD2 = -W1SD2
      W0SD10 = -W0SD10
      W1SD10 = -W1SD10
      W0SD11 = -W0SD11
    end if
    if (mod(NORB_DZ-LRI,2) == 1) then
      W0SD3 = -W0SD3
      W1SD3 = -W1SD3
      W0SD4 = -W0SD4
      W1SD4 = -W1SD4
      W0SD12 = -W0SD12
      W0SD13 = -W0SD13
    end if
    IWDL = JUST(LRJ,LRI)
    IWDL1 = JUST(LRI,LRJ)
    !*******************************************************************
    ! SD1(8-2) C(11)-A&r(23)-
    if (LMI == JMR) then
      IWDL = JUST(LRJ,LRI)
      IWDR = JUD(LRI)
      VLOP0 = W0*W0SD2
      !LIST = LIST3(LRJ,LRA,LRJ)
      !WL = VLOP0*(VOINT(LRJ,LRA)+VINT_CI(LIST))
      WL = VLOP0
      call PRODAB_1(3,JPEL,IWDL,IWDR,JWL,JWR,WL,JPER,LRJ,LRA)
      call TRANS_IJKL_INTPOS(LRA,LRJ,LRJ,LRJ,NXO)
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
      ! SD1(8-10) D&r&l(11)B^l(23)
      VLOP0 = W0*W0SD10
      VLOP1 = W1*W1SD10
      !LIST = LIST3(LRJ,LRA,LRI)
      !WL = WL+(VLOP0-VLOP1)*vint_ci(LIST)-2*VLOP0*VINT_CI(LIST+1)

      WL = VLOP0-VLOP1
      call TRANS_IJKL_INTPOS(LRA,LRI,LRJ,LRI,NXO)
      call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,WL,JPER,NXO)
      WL = -VLOP0*2
      call TRANS_IJKL_INTPOS(LRA,LRJ,LRI,LRI,NXO)
      call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,WL,JPER,NXO)

      ! SD1(8-11) (11)D&r&l(33)B^l(23)
      ! SD1(8-11) D&r&l(33)C"(11)B^l(23)
      VLOP0 = W0*W0SD11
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
    ! SD1(8-3) A&r(13)-C'(21)-
    if (LMJ == JMR) then
      VLOP0 = -W0*W0SD3
      !-----------------------------------------------------------------
      ! lyb
      IWDL = JUST(LRJ,LRI)
      IWDR = JUD(LRJ)

      !LIST = LIST3(LRI,LRA,LRI)
      !WL = VOINT(LRI,LRA)+VINT_CI(LIST)
      WL = VLOP0
      !write(nf2,'(a3,5I8)') 'sdd',JPEL,IWDL,IWDR,JWL,JWR
      call PRODAB_1(3,JPEL,IWDL,IWDR,JWL,JWR,WL,JPER,LRI,LRA)
      call TRANS_IJKL_INTPOS(LRA,LRI,LRI,LRI,NXO)
      call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,WL,JPER,NXO)

      !LIST = LIST3(LRI,LRA,LRJ)
      !WL = WL+VINT_CI(LIST+1)+JB_SYS*VINT_CI(LIST)
      WL = VLOP0
      call TRANS_IJKL_INTPOS(LRA,LRI,LRJ,LRJ,NXO)
      call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,WL,JPER,NXO)
      WL = VLOP0*JB_SYS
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
      ! SD1(8-12) Drl(33)-BL(13)-C'(21)-
      !IWDL = JUST(LRJ,LRI)
      !IWDR = JUD(LRJ)
      VLOP0 = -W0*W0SD12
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
    ! SD1(8-4) A&r(23)-C'(11)-
    if (LMJ == JMR) then
      !-----------------------------------------------------------------
      ! lyb
      IWDL = JUST(LRI,LRJ)
      IWDR = JUD(LRJ)
      VLOP0 = -W0*W0SD4
      !LIST = LIST3(LRI,LRA,LRI)
      !WL = VOINT(LRI,LRA)+VINT_CI(LIST)
      WL = VLOP0
      call PRODAB_1(3,JPEL,IWDL,IWDR,JWL,JWR,WL,JPER,LRI,LRA)
      call TRANS_IJKL_INTPOS(LRA,LRI,LRI,LRI,NXO)
      call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,WL,JPER,NXO)

      !LIST = LIST3(LRI,LRA,LRJ)
      !WL = WL+VINT_CI(LIST+1)-VINT_CI(LIST)
      WL = VLOP0
      call TRANS_IJKL_INTPOS(LRA,LRI,LRJ,LRJ,NXO)
      call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,WL,JPER,NXO)
      WL = -VLOP0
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
      ! SD1(8-13) Drl(33)-BL(23)-C'(11)-
      !IWDL = JUST(LRI,LRJ)
      !IWDR = JUD(LRJ)
      VLOP0 = -W0*W0SD13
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
    ! SD1(8-5) A&r(13)B&r(23)B^r(31)
    do LRD=LRJ+1,NORB_DZ
      LMD = LSM_INN(LRD)
      if (LMD /= JMR) cycle
      IWDL = JUST(LRJ,LRI)
      IWDR = JUD(LRD)
      W0SD5 = W0_SD1(5)
      W1SD5 = W1_SD1(5)
      NI = mod(LRJ-LRI+NORB_DZ-LRD,2)
      if (NI == 0) W0SD5 = -W0SD5
      if (NI == 0) W1SD5 = -W1SD5
      VLOP0 = W0*W0SD5
      VLOP1 = W1*W1SD5
      !LIST = LIST4(LRI,LRJ,LRD,LRA)
      !WL = (VLOP0-VLOP1)*vint_ci(LIST+2)+(VLOP0+VLOP1)*vint_ci(LIST)      !1.3
      WL = VLOP0-VLOP1
      call TRANS_IJKL_INTPOS(LRA,LRI,LRJ,LRD,NXO)
      call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,WL,JPER,NXO)
      WL = VLOP0+VLOP1
      call TRANS_IJKL_INTPOS(LRA,LRJ,LRD,LRI,NXO)
      call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,WL,JPER,NXO)
      !call PRODAB(3,JPEL,IWDL,IWDR,JWL,JWR,WL,JPER)
      ! SD1(8-6) A&r(23)B&r(13)B^r(31)
      IWDL = JUST(LRI,LRJ)
      W0SD6 = W0_SD1(6)
      W1SD6 = W1_SD1(6)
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
    ! SD1(8-7) A&r(13)B&l(31)B^l(23)
    do LRD=LRI+1,LRJ-1
      LMD = LSM_INN(LRD)
      if (LMD /= JMR) cycle
      IWDR = JUD(LRD)
      IWDL = JUST(LRJ,LRI)
      W0SD7 = W0_SD1(7)
      W1SD7 = W1_SD1(7)
      NI = mod(LRD-LRI+NORB_DZ-LRJ,2)
      if (NI == 0) W0SD7 = -W0SD7
      if (NI == 0) W1SD7 = -W1SD7
      VLOP0 = W0*W0SD7
      VLOP1 = W1*W1SD7
      !LIST = LIST4(LRI,LRD,LRJ,LRA)
      !WL = (VLOP0-VLOP1)*vint_ci(LIST+2)-2*VLOP0*vint_ci(LIST+1)      !1.2
      WL = VLOP0-VLOP1
      call TRANS_IJKL_INTPOS(LRA,LRI,LRD,LRJ,NXO)
      call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,WL,JPER,NXO)
      WL = -2*VLOP0
      call TRANS_IJKL_INTPOS(LRA,LRJ,LRD,LRI,NXO)
      call PRODAB_2(3,JPEL,IWDL,IWDR,JWL,JWR,WL,JPER,NXO)

      !call PRODAB(3,JPEL,IWDL,IWDR,JWL,JWR,WL,JPER)
      ! SD1(8-8) A&r(23)B&l(31)B^l(13)
      IWDL = JUST(LRI,LRJ)
      W0SD8 = W0_SD1(8)
      W1SD8 = W1_SD1(8)
      NI = mod(LRD-LRI+NORB_DZ-LRJ,2)
      if (NI == 0) W0SD8 = -W0SD8
      if (NI == 0) W1SD8 = -W1SD8
      VLOP0 = W0*W0SD8
      VLOP1 = W1*W1SD8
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
  end do
end do

end subroutine SDD_HEAD_DBL_TAIL_ACT_G
