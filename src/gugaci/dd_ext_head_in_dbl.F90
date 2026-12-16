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

subroutine dd_ext_head_in_dbl()

use gugaci_global, only: ipae, ipael, jb_sys, jml, jmr, jpad, jpadl, jpadlr, jud, just, linelp, logic_dh, lp_lwei, lp_rwei, &
                         lpnew_lwei, lpnew_rwei, lsm_inn, mhlp, mtype, nlg1, nlg2, norb_dz, norb_frz, vplp_w0, vplp_w1, &
                         vplpnew_w0, vplpnew_w1, w0_dd, w0_dv, w0_sd, w0_ss, w0_td, w0_tt, w0_vv, w1_dd, w1_ss, w1_st, w1_tt
use Symmetry_Info, only: Mul
use Constants, only: Zero
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp) :: iwal, iwar, iwdl, iwdr, jmlr, lmi, lmij, lmj, lmk, lmki, lpok, lr0, lra, lri, lrj, lrk, mpl, ni, nk
real(kind=wp) :: w0dd1, w0dd2, w0dd3, w0dv1, w0sd1, w0sd2, w0sd3, w0sd4, w0ss15, w0ss17, w0ss20, w0td1, w0tt2, w0tt3, w1dd1, &
                 w1dd2, w1ss15, w1ss17, w1tt2
integer(kind=iwp), external :: iwalk_ad

LOGIC_DH = .true.
JMLR = Mul(JML,JMR)
LPOK = JPADLR
select case (LPOK)
  case (1)
    !===================================================================
    ! SS(1)   ACT -C"-
    !-------------------------------------------------------------------
    ! SS(1-9)  Ar(23)-C'(11)-Bl(32)- ACT -C"-
    ! SS(1-11) Ar(13)-Bl(31)-C"(22)- ACT -C"-
    ! SS(1-12) Ar(13)-Bl(32)-C"(21)- ACT -C"-
    ! SS(1-13) Ar(23)-Bl(31)-C"(12)- ACT -C"-
    ! SS(1-16) (11)-Drl(22)-         ACT -C"-
    ! SS(1-18) Drl(11)-C"(22)-       ACT -C"-
    ! SS(1-19) Drl(12)-C"(21)-       ACT -C"-
    ! SS(1-20) (11)-Drl(33)-C"(22)-  ACT -C"-
    ! SS(1-20) Drl(33)-C"(11)-C"(22)-ACT -C"-
    !-------------------------------------------------------------------
    ! SS(1)   ACT 14: -C"-
    if (LINELP /= 14) return
    if (NLG2 == 1) then
      if (JB_SYS > 0) then
        LRA = NLG1
        call SS_Drl_ACT_C_DD_EXT_SGT0()
      end if
      W0SS15 = W0_SS(15)
      W1SS15 = W1_SS(15)
      W0SS17 = W0_SS(17)
      W1SS17 = W1_SS(17)
      W0SS20 = W0_SS(20)
      if ((JML == 1) .and. (JMR == 1)) then
        ! SS(1-20) Drl(33)-C"(00)-       ACT -C"-
        do LR0=NORB_FRZ+1,NORB_DZ
          IWDL = JUST(LR0,LR0)
          IWDR = IWDL
          do MPL=1,MHLP
            IWAL = LPNEW_LWEI(MPL)
            IWAR = LPNEW_RWEI(MPL)
            LP_LWEI(MPL) = IWALK_AD(JPADL,IpaeL,IWAL,IWDL)
            LP_RWEI(MPL) = IWALK_AD(JPAD,Ipae,IWAR,IWDR)
          end do
          do MPL=1,MTYPE
            VPLP_W0(MPL) = VPLPNEW_W0(MPL)*W0SS20
            VPLP_W1(MPL) = Zero
          end do
          do LRK=1,NORB_DZ
            if (LRK == LR0) cycle
            call Drl_DD_EXT(LRK)
          end do
        end do
      end if
      do LRI=NORB_FRZ+1,NORB_DZ-1
        LMI = LSM_INN(LRI)
        do LRJ=LRI+1,NORB_DZ
          LMJ = LSM_INN(LRJ)
          LMIJ = Mul(LMI,LMJ)
          if ((LMIJ /= JML) .or. (LMIJ /= JMR)) cycle
          IWDL = JUST(LRI,LRJ)
          IWDR = IWDL
          do MPL=1,MHLP
            IWAL = LPNEW_LWEI(MPL)
            IWAR = LPNEW_RWEI(MPL)
            LP_LWEI(MPL) = IWALK_AD(JPADL,IpaeL,IWAL,IWDL)
            LP_RWEI(MPL) = IWALK_AD(JPAD,Ipae,IWAR,IWDR)
          end do
          ! SS(1-15) (22)-Drl(11)-         ACT -C"-
          do MPL=1,MTYPE
            VPLP_W0(MPL) = VPLPNEW_W0(MPL)*W0SS15
            VPLP_W1(MPL) = VPLPNEW_W1(MPL)*W1SS15
          end do
          call Drl_DD_EXT(LRJ)
          ! SS(1-17) Drl(22)-C"(11)-       ACT -C"-
          do MPL=1,MTYPE
            VPLP_W0(MPL) = VPLPNEW_W0(MPL)*W0SS17
            VPLP_W1(MPL) = VPLPNEW_W1(MPL)*W1SS17
          end do
          call Drl_DD_EXT(LRI)
          ! SS(1-20) (22)(11)Drl(33)-      ACT -C"-
          ! SS(1-20) (22)Drl(33)-C"(11)-   ACT -C"-
          ! SS(1-20) Drl(33)-C"(22)-C"(11)-ACT -C"-
          do MPL=1,MTYPE
            VPLP_W0(MPL) = VPLPNEW_W0(MPL)*W0SS20
            VPLP_W1(MPL) = Zero
          end do
          do LRK=1,NORB_DZ
            if (LRK == LRI) cycle
            if (LRK == LRJ) cycle
            call Drl_DD_EXT(LRK)
          end do
        end do
      end do
    else
      do LRI=NORB_FRZ+1,NORB_DZ-1
        do LRJ=LRI+1,NORB_DZ
          call SS2_EXT(LRI,LRJ,NK)
          if (NK /= 0) call Ar_BL_DD_EXT(LRI,LRJ,1)
          call SS4_EXT(LRI,LRJ,NK)
          if (NK /= 0) call Ar_BL_DD_EXT(LRI,LRJ,1)
          call SS5_EXT(LRI,LRJ,NK)
          if (NK /= 0) call Ar_BL_DD_EXT(LRI,LRJ,NK)
          call SS10_EXT(LRI,LRJ,NK)
          if (NK /= 0) call Ar_BL_DD_EXT(LRI,LRJ,NK)
          call SS14_EXT(LRI,LRJ,NK)
          if (NK /= 0) call Ar_BL_DD_EXT(LRI,LRJ,NK)
          !if (JROUTE_SYS > 1) then
          !  call SS1_EXT(LRI,LRJ)
          !  call Ar_BL_DD_EXT(LRI,LRJ,1)
          !  call SS3_EXT(LRI,LRJ)
          !  call Ar_BL_DD_EXT(LRI,LRJ,1)
          !end if
        end do
      end do
      if (JB_SYS > 0) then
        call SS_ArBr_ACT_C_DD_EXT_SGT0()
        call SS_S_Drl_ACT_C_DD_EXT_SGT0()
      end if
    end if

  case (2)
    !===================================================================
    ! ST(2)   ACT -C"-
    !if (JB_SYS > 0) call ST_Drl_ACT_C_DD_EXT()
    !if (JB_SYS > 0) call ST_ArBl_ACT_C_DD_EXT_SGT0()

    if ((LINELP /= 14) .or. (NLG2 == 1)) return
    if (JB_SYS > 0) call ST_Drl_ACT_C_DD_EXT_SGT0()
    if (JB_SYS > 0) call ST_ArBl_ACT_C_DD_EXT_SGT0()
    do LRI=NORB_FRZ+1,NORB_DZ-1
      do LRJ=LRI+1,NORB_DZ
        call ST1_EXT(LRI,LRJ,NK)
        if (NK /= 0) call Ar_BL_DD_EXT(LRI,LRJ,1)
        call ST2_EXT(LRI,LRJ,NK)
        if (NK /= 0) call Ar_BL_DD_EXT(LRI,LRJ,NK)
        call ST4_EXT(LRI,LRJ,NK,1)
        if (NK /= 0) call Ar_BL_DD_EXT(LRI,LRJ,NK)
        call ST4_EXT(LRI,LRJ,NK,-1)
        if (NK /= 0) call Ar_BL_DD_EXT(LRI,LRJ,NK)
      end do
    end do

    do LRI=NORB_FRZ+1,NORB_DZ-1
      LMI = LSM_INN(LRI)
      do LRJ=LRI+1,NORB_DZ
        LMJ = LSM_INN(LRJ)
        LMIJ = Mul(LMI,LMJ)
        if ((LMIJ /= JML) .or. (LMIJ /= JMR)) cycle
        ! ST(2-5) (22)Drl(12)-          ACT -C"-
        IWDL = JUST(LRI,LRJ)
        IWDR = JUST(LRI,LRJ)
        do MPL=1,MHLP
          IWAL = LPNEW_LWEI(MPL)
          IWAR = LPNEW_RWEI(MPL)
          LP_LWEI(MPL) = IWALK_AD(JPADL,IpaeL,IWAL,IWDL)
          LP_RWEI(MPL) = IWALK_AD(JPAD,Ipae,IWAR,IWDR)
        end do
        do MPL=1,MTYPE
          VPLP_W0(MPL) = Zero
          VPLP_W1(MPL) = VPLPNEW_W1(MPL)*W1_ST(5)
        end do
        call Drl_DD_EXT(LRJ)
        ! ST(2-6) Drl(22)-C"(12)-       ACT -C"-
        do MPL=1,MTYPE
          VPLP_W0(MPL) = Zero
          VPLP_W1(MPL) = VPLPNEW_W1(MPL)*W1_ST(6)
        end do
        call Drl_DD_EXT(LRI)
        !---------------------------------------------------------------
        ! ST(2-3) Ar(13)-C'(22)-Bl(32)-   ACT -C"-
        ! ST(2-3) Ar(13)-Bl(32)-C'(22)-   ACT -C"-
        ! ST(2-7) Drl(12)-C"(22)-         ACT -C"-
        !---------------------------------------------------------------
      end do
    end do

  case (3)
    !===================================================================
    ! TS(3) D&R^L-  ACT -C"-
    if ((LINELP /= 14) .or. (NLG2 == 1)) return
    if (JB_SYS > 0) call TS_ArBl_ACT_C_DD_EXE_SGT0()
    do LRI=NORB_FRZ+1,NORB_DZ-1
      do LRJ=LRI+1,NORB_DZ
        call TS1_EXT(LRI,LRJ,NK)
        if (NK /= 0) call Ar_BL_DD_EXT(LRI,LRJ,1)
        call TS2_EXT(LRI,LRJ,NK,1)
        if (NK /= 0) call Ar_BL_DD_EXT(LRI,LRJ,NK)
        call TS2_EXT(LRI,LRJ,NK,-1)
        if (NK /= 0) call Ar_BL_DD_EXT(LRI,LRJ,NK)
        call TS4_EXT(LRI,LRJ,NK)
        if (NK /= 0) call Ar_BL_DD_EXT(LRI,LRJ,NK)
      end do
    end do

  case (4)
    !===================================================================
    ! STT(4) ArBl-  ACT -C"-
    if ((LINELP /= 14) .or. (NLG2 == 1)) return
    LRA = NLG1
    call STT_ArBl_ACT_C_DD_EXT_SGT1()

  case (5)
    !===================================================================
    ! TTS(3) ArBl-  ACT -C"-
    if ((LINELP /= 14) .or. (NLG2 == 1)) return
    call TTS_ArBl_ACT_C_DD_EXT_SGT1()
    call TTS_Drl_ACT_C_DD_EXT_SGT1()

  case default ! (6)
    !===================================================================
    ! SD(6)    ACT: -B&L-
    if (LINELP /= 17) return
    LRA = NLG1
    if (JB_SYS > 0) call SD_Ar_ACT_Bl_DD_EXT_SGT0(LRA)
    do LRI=NORB_FRZ+1,NORB_DZ
      LMI = LSM_INN(LRI)
      if (LMI /= JMLR) cycle
      W0SD1 = W0_SD(1)
      W0SD2 = W0_SD(2)
      W0SD3 = -W0_SD(3)
      W0SD4 = -W0_SD(4)
      NI = mod(NORB_DZ-LRI,2)
      if (NI == 1) W0SD1 = -W0SD1
      if (NI == 1) W0SD2 = -W0SD2
      if (NI == 1) W0SD3 = -W0SD3
      if (NI == 1) W0SD4 = -W0SD4
      if ((JML == 1) .and. (LMI == JMR)) then
        ! SD(6-1) A&r(02)-
        IWDL = JUST(LRI,LRI)
        IWDR = JUD(LRI)
        do MPL=1,MHLP
          IWAL = LPNEW_LWEI(MPL)
          IWAR = LPNEW_RWEI(MPL)
          LP_LWEI(MPL) = IWALK_AD(JPADL,IpaeL,IWAL,IWDL)
          LP_RWEI(MPL) = IWALK_AD(JPAD,Ipae,IWAR,IWDR)
        end do
        do MPL=1,MTYPE
          VPLP_W0(MPL) = VPLPNEW_W0(MPL)*W0SD1
          VPLP_W1(MPL) = VPLPNEW_W1(MPL)*W0SD1
        end do
        call Ar_BL_DD_EXT(LRI,LRA,1)
      end if
      ! SD(6-2) C(22)-A&r(13)-
      do LRK=NORB_FRZ+1,LRI-1
        LMK = LSM_INN(LRK)
        LMKI = Mul(LMK,LMI)
        if ((LMKI == JML) .and. (LMK == JMR)) then
          IWDL = JUST(LRK,LRI)
          IWDR = JUD(LRK)
          do MPL=1,MHLP
            IWAL = LPNEW_LWEI(MPL)
            IWAR = LPNEW_RWEI(MPL)
            LP_LWEI(MPL) = IWALK_AD(JPADL,IpaeL,IWAL,IWDL)
            LP_RWEI(MPL) = IWALK_AD(JPAD,Ipae,IWAR,IWDR)
          end do
          do MPL=1,MTYPE
            VPLP_W0(MPL) = VPLPNEW_W0(MPL)*W0SD2
            VPLP_W1(MPL) = VPLPNEW_W1(MPL)*W0SD2
          end do
          call Ar_BL_DD_EXT(LRI,LRA,1)
        end if
      end do
      ! SD(6-4) A&r(23)-C'(12)-
      do LRK=LRI+1,NORB_DZ
        LMK = LSM_INN(LRK)
        LMKI = Mul(LMK,LMI)
        if ((LMKI /= JML) .or. (LMK /= JMR)) cycle
        !......................03_01....................................
        !if (jroute_sys > 1) then
        !  ! SD(6-3) A&r(13)-C'(22)-
        !  IWDL = JUST(LRK,LRI)
        !  IWDR = JUD(LRK)
        !  do MPL=1,MHLP
        !    IWAL = LPNEW_LWEI(MPL)
        !    IWAR = LPNEW_RWEI(MPL)
        !    LP_LWEI(MPL) = IWALK_AD(JPADL,IpaeL,IWAL,IWDL)
        !    LP_RWEI(MPL) = IWALK_AD(JPAD,Ipae,IWAR,IWDR)
        !  end do
        !  do MPL=1,MTYPE
        !    VPLP_W0(MPL) = VPLPNEW_W0(MPL)*W0SD3
        !    VPLP_W1(MPL) = VPLPNEW_W1(MPL)*W0SD3
        !  end do
        !  call Ar_BL_DD_EXT(LRI,LRA,1)
        !end if
        !.......................03_01...................................
        IWDL = JUST(LRI,LRK)
        IWDR = JUD(LRK)
        do MPL=1,MHLP
          IWAL = LPNEW_LWEI(MPL)
          IWAR = LPNEW_RWEI(MPL)
          LP_LWEI(MPL) = IWALK_AD(JPADL,IpaeL,IWAL,IWDL)
          LP_RWEI(MPL) = IWALK_AD(JPAD,Ipae,IWAR,IWDR)
        end do
        do MPL=1,MTYPE
          VPLP_W0(MPL) = VPLPNEW_W0(MPL)*W0SD4
          VPLP_W1(MPL) = VPLPNEW_W1(MPL)*W0SD4
        end do
        call Ar_BL_DD_EXT(LRI,LRA,1)
      end do
    end do

  case (8)
    !===================================================================
    ! SDD(8) Ar- ACT -Bl-
    if (LINELP /= 17) return
    LRA = NLG1
    call SDD_Ar_ACT_Bl_DD_EXT_SGT0(LRA)

  case (11)
    !===================================================================
    ! TT(11-1) (22)Ar(23)-Bl(32)-      IGF=1   ACT -C"-
    ! TT(11-1) Ar(23)-Bl(32)-C"(22)-  IGF=1    ACT -C"-
    ! TT(11-1) Ar(23)-C'(22)-Bl(32)-  IGF=-1    ACT -C"-
    if (LINELP /= 14) return
    if (NLG2 == 1) then
      W0TT2 = W0_TT(2)
      W1TT2 = W1_TT(2)
      W0TT3 = W0_TT(3)
      do LRI=NORB_FRZ+1,NORB_DZ-1
        LMI = LSM_INN(LRI)
        do LRJ=LRI+1,NORB_DZ
          LMJ = LSM_INN(LRJ)
          LMIJ = Mul(LMI,LMJ)
          if ((LMIJ /= JML) .or. (LMIJ /= JMR)) cycle
          ! TT(11-2) (22)Drl(22)-
          ! TT(11-2) Drl(22)-C"(22)-
          do MPL=1,MTYPE
            VPLP_W0(MPL) = VPLPNEW_W0(MPL)*W0TT2
            VPLP_W1(MPL) = VPLPNEW_W1(MPL)*W1TT2
          end do
          IWDL = JUST(LRI,LRJ)
          IWDR = IWDL
          do MPL=1,MHLP
            IWAL = LPNEW_LWEI(MPL)
            IWAR = LPNEW_RWEI(MPL)
            LP_LWEI(MPL) = IWALK_AD(JPADL,IpaeL,IWAL,IWDL)
            LP_RWEI(MPL) = IWALK_AD(JPAD,Ipae,IWAR,IWDR)
          end do
          call Drl_DD_EXT(LRI)
          call Drl_DD_EXT(LRJ)
          do MPL=1,MTYPE
            VPLP_W0(MPL) = VPLPNEW_W0(MPL)*W0TT3
            VPLP_W1(MPL) = Zero
          end do
          do LRK=1,NORB_DZ
            if (LRK == LRI) cycle
            if (LRK == LRJ) cycle
            LMK = LSM_INN(LRK)
            LMKI = Mul(LMK,LMI)
            ! TT(11-3) Drl(33)-C"(22)-C"(22)-
            ! TT(11-3) (22)Drl(33)-C"(22)-
            ! TT(11-3) (22)(22)Drl(33)-
            call Drl_DD_EXT(LRK)
          end do
        end do
      end do
    else
      do LRI=NORB_FRZ+1,NORB_DZ-1
        do LRJ=LRI+1,NORB_DZ
          call TT1_EXT(LRI,LRJ,NK,1)
          call Ar_BL_DD_EXT(LRI,LRJ,NK)
          call TT1_EXT(LRI,LRJ,NK,-1)
          call Ar_BL_DD_EXT(LRI,LRJ,NK)
        end do
      end do
    end if

  case (12)
    !===================================================================
    ! TTTT(12) Drl- ArBl-  ACT -C"-
    if (LINELP /= 14) return
    if (NLG2 == 1) then
      call TTTT_Drl_ACT_C_DD_EXT_SGT1()
    else
      call TTTT_ArBl_ACT_C_DD_EXT_SGT1()
    end if

  case (13)
    !===================================================================
    ! TD(13) ACT -B&L-
    if (LINELP /= 17) return
    LRA = NLG1
    do LRI=NORB_FRZ+1,NORB_DZ
      LMI = LSM_INN(LRI)
      if (LMI /= JMLR) cycle
      W0TD1 = W0_TD(1)
      NI = mod(NORB_DZ-LRI,2)
      if (NI == 1) W0TD1 = -W0TD1

      do LRK=NORB_FRZ+1,LRI-1
        LMK = LSM_INN(LRK)
        if (LMK == JMR) then
          ! TD(13-1) C(22)-A&r(23)-
          IWDL = JUST(LRK,LRI)
          IWDR = JUD(LRK)
          do MPL=1,MHLP
            IWAL = LPNEW_LWEI(MPL)
            IWAR = LPNEW_RWEI(MPL)
            LP_LWEI(MPL) = IWALK_AD(JPADL,IpaeL,IWAL,IWDL)
            LP_RWEI(MPL) = IWALK_AD(JPAD,Ipae,IWAR,IWDR)
          end do
          do MPL=1,MTYPE
            VPLP_W0(MPL) = VPLPNEW_W0(MPL)*W0TD1
            VPLP_W1(MPL) = VPLPNEW_W1(MPL)*W0TD1
          end do
          call Ar_BL_DD_EXT(LRI,LRA,1)
        end if
      end do
      do LRK=LRI+1,NORB_DZ
        LMK = LSM_INN(LRK)
        if (LMK == JMR) then
          ! TD(13-1) A&r(23)-C'(22)-
          IWDL = JUST(LRI,LRK)
          IWDR = JUD(LRK)
          do MPL=1,MHLP
            IWAL = LPNEW_LWEI(MPL)
            IWAR = LPNEW_RWEI(MPL)
            LP_LWEI(MPL) = IWALK_AD(JPADL,IpaeL,IWAL,IWDL)
            LP_RWEI(MPL) = IWALK_AD(JPAD,Ipae,IWAR,IWDR)
          end do
          do MPL=1,MTYPE
            VPLP_W0(MPL) = -VPLPNEW_W0(MPL)*W0TD1
            VPLP_W1(MPL) = -VPLPNEW_W1(MPL)*W0TD1
          end do
          call Ar_BL_DD_EXT(LRI,LRA,1)
        end if
      end do
    end do

  case (15)
    !===================================================================
    ! T1D1(15) Ar- ACT -Bl-
    if (LINELP /= 17) return
    LRA = NLG1
    call TTDD_Ar_ACT_Bl_DD_EXT_SGT1(LRA)

  case (19)
    !===================================================================
    ! DD(19) ACT -C"- ..................................................
    if (LINELP /= 14) return
    if (NLG2 == 1) then
      W0DD2 = W0_DD(2)
      W1DD2 = W1_DD(2)
      W0DD3 = W0_DD(3)
      do LRI=NORB_FRZ+1,NORB_DZ
        LMI = LSM_INN(LRI)
        if (LMI /= JML) cycle
        ! DD(19-2) Drl(22)-
        do MPL=1,MTYPE
          VPLP_W0(MPL) = VPLPNEW_W0(MPL)*W0DD2
          VPLP_W1(MPL) = VPLPNEW_W1(MPL)*W1DD2
        end do
        IWDL = JUD(LRI)
        IWDR = IWDL
        do MPL=1,MHLP
          IWAL = LPNEW_LWEI(MPL)
          IWAR = LPNEW_RWEI(MPL)
          LP_LWEI(MPL) = IWALK_AD(JPADL,IpaeL,IWAL,IWDL)
          LP_RWEI(MPL) = IWALK_AD(JPAD,Ipae,IWAR,IWDR)
        end do
        call Drl_DD_EXT(LRI)
        do MPL=1,MTYPE
          VPLP_W0(MPL) = VPLPNEW_W0(MPL)*W0DD3
          VPLP_W1(MPL) = Zero
        end do
        ! DD(19-3) (22)Drl(33)-
        ! DD(19-3) Drl(33)-C"(22)-
        do LRK=1,NORB_DZ
          if (LRK == LRI) cycle
          LMK = LSM_INN(LRK)
          LMKI = Mul(LMK,LMI)
          call Drl_DD_EXT(LRK)
        end do
      end do
    else
      do LRI=NORB_FRZ+1,NORB_DZ-1
        LMI = LSM_INN(LRI)
        do LRJ=LRI+1,NORB_DZ
          LMJ = LSM_INN(LRJ)
          LMIJ = Mul(LMI,LMJ)
          if (LMIJ /= JMLR) cycle
          W0DD1 = W0_DD(1)
          W1DD1 = W1_DD(1)
          NI = mod(LRJ-LRI,2)
          if (NI == 0) then
            W0DD1 = -W0DD1
            W1DD1 = -W1DD1
          end if
          if ((LMI == JML) .and. (LMJ == JMR)) then
            ! DD(19-1) Ar(23)-Bl(32)-      ACT -C"-
            do MPL=1,MTYPE
              VPLP_W0(MPL) = VPLPNEW_W0(MPL)*W0DD1
              VPLP_W1(MPL) = VPLPNEW_W1(MPL)*W1DD1
            end do
            IWDL = JUD(LRI)
            IWDR = JUD(LRJ)
            do MPL=1,MHLP
              IWAL = LPNEW_LWEI(MPL)
              IWAR = LPNEW_RWEI(MPL)
              LP_LWEI(MPL) = IWALK_AD(JPADL,IpaeL,IWAL,IWDL)
              LP_RWEI(MPL) = IWALK_AD(JPAD,Ipae,IWAR,IWDR)
            end do
            call Ar_BL_DD_EXT(LRI,LRJ,1)
          end if
        end do
      end do
    end if

  case (20)
    !===================================================================
    ! DDDD(19) ACT -C"- ................................................
    if (LINELP /= 14) return
    if (NLG2 == 1) then
      call DDDD_Drl_ACT_C_DD_EXT_SGT0()
    else
      call DDDD_ArBl_ACT_C_DD_EXT_SGT0()
    end if

  case (21)
    !===================================================================
    ! DD1(19) ACT -C"- .................................................
    if ((LINELP /= 14) .or. (NLG2 /= 2)) return
    call DD1_ArBl_ACT_C_DD_EXT_SGT0()

  case (22)
    !===================================================================
    ! D1D(19) ACT -C"- .................................................
    if (LINELP /= 14) return
    !if (NLG2 == 1) then
    call D1D_Drl_ACT_C_DD_EXT_SGT0()
    !else
    call D1D_ArBl_ACT_C_DD_EXT_SGT0()
    !end if

  case (23)
    !===================================================================
    ! DV(23) ACT -C'-..................................................
    if (LINELP /= 17) return
    LRA = NLG1
    do LRI=NORB_FRZ+1,NORB_DZ
      LMI = LSM_INN(LRI)
      if (LMI /= JMLR) cycle
      W0DV1 = W0_DV(1)
      NI = mod(NORB_DZ-LRI,2)
      if (NI == 1) W0DV1 = -W0DV1
      ! DV(23-1) A&r(23)-
      IWDL = JUD(LRI)
      IWDR = 0
      do MPL=1,MHLP
        IWAL = LPNEW_LWEI(MPL)
        IWAR = LPNEW_RWEI(MPL)
        LP_LWEI(MPL) = IWALK_AD(JPADL,IpaeL,IWAL,IWDL)
        LP_RWEI(MPL) = IWALK_AD(JPAD,Ipae,IWAR,IWDR)
      end do
      do MPL=1,MTYPE
        VPLP_W0(MPL) = VPLPNEW_W0(MPL)*W0DV1
        VPLP_W1(MPL) = VPLPNEW_W1(MPL)*W0DV1
      end do
      call Ar_BL_DD_EXT(LRI,LRA,1)
    end do

  case (24)
    !===================================================================
    ! D1V(24) Ar- ACT -Bl-..............................................
    if (LINELP /= 17) return
    LRA = NLG1
    call D1V_Ar_ACT_Bl_DD_EXT_SGT0(LRA)

  case (25)
    !===================================================================
    ! VV(25) ACT -BL- ..................................................
    if ((LINELP /= 14) .or. (NLG2 /= 1)) return
    ! VV(25) Drl(33)-
    IWDL = 0
    IWDR = 0
    do MPL=1,MTYPE
      VPLP_W0(MPL) = VPLPNEW_W0(MPL)*W0_VV
      VPLP_W1(MPL) = Zero
    end do
    do MPL=1,MHLP
      IWAL = LPNEW_LWEI(MPL)
      IWAR = LPNEW_RWEI(MPL)
      LP_LWEI(MPL) = IWALK_AD(JPADL,IpaeL,IWAL,IWDL)
      LP_RWEI(MPL) = IWALK_AD(JPAD,Ipae,IWAR,IWDR)
    end do
    do LRK=1,NORB_DZ
      call Drl_DD_EXT(LRK)
    end do

  case (7,9:10,14,16:18,26)
end select

end subroutine dd_ext_head_in_dbl
