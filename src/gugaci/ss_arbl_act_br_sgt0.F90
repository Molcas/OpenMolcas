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

subroutine SS_ARBL_ACT_BR_SGT0(LIN,LRA)
!=======================================================================
! SS(1-1)  Ar(01)-Bl(32)-
! SS(1-3)  Ar(13)-Bl(20)-
! SS(1-6)  (11)-Ar(23)-Bl(32)-
! SS(1-7)  Ar(13)-C'(21)-Bl(32)-
! SS(1-8)  Ar(13)-C'(22)-Bl(31)-
! SS(1-9)  Ar(23)-C'(11)-Bl(32)-
! SS(1-11) Ar(13)-Bl(31)-C"(22)-
! SS(1-12) Ar(13)-Bl(32)-C"(21)-
! SS(1-13) Ar(23)-Bl(31)-C"(12)-
!=======================================================================

use gugaci_global, only: iml, imr, intind_ijka, ipae, ipael, jml, jmr, jpad, jpadl, just, lp_lwei, lp_rwei, lpnew_lwei, &
                         lpnew_rwei, lsm_inn, mhlp, mtype, ngw2, ngw3, norb_dz, norb_frz, vplp_w0, vplp_w1, vplpnew_w0, &
                         vplpnew_w1, w0_ss, w1_ss
use Symmetry_Info, only: Mul
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: lin, lra
integer(kind=iwp) :: ijk, intpos, isma, iwal, iwar, iwdl, iwdr, jmlr, lmi, lmij, lmj, lmk, lri, lrj, lrk, mpl, ni
real(kind=wp) :: w0ss1, w0ss11, w0ss12, w0ss13, w0ss3, w0ss6, w0ss7, w0ss8, w0ss9, w1ss1, w1ss11, w1ss12, w1ss13, w1ss3, w1ss6, &
                 w1ss7, w1ss8, w1ss9
integer(kind=iwp), external :: iwalk_ad

JMLR = Mul(JML,JMR)
ISMA = Mul(IML,IMR)
do LRI=NORB_FRZ+1,NORB_DZ
  LMI = LSM_INN(LRI)
  do LRJ=LRI+1,NORB_DZ
    LMJ = LSM_INN(LRJ)
    LMIJ = Mul(LMI,LMJ)
    if (LMIJ /= JMLR) cycle
    IJK = LRI-NORB_FRZ+NGW2(LRJ-NORB_FRZ)+NGW3(LRA-NORB_FRZ)
    intpos = INTIND_IJKA(IJK)
    !-------------------------------------------------------------------
    W0SS1 = W0_SS(1)
    W1SS1 = W1_SS(1)
    W0SS3 = W0_SS(3)
    W1SS3 = W1_SS(3)
    W0SS6 = W0_SS(6)
    W1SS6 = W1_SS(6)
    W0SS7 = W0_SS(7)
    W1SS7 = W1_SS(7)
    W0SS8 = W0_SS(8)
    W1SS8 = W1_SS(8)
    W0SS9 = W0_SS(9)
    W1SS9 = W1_SS(9)
    W0SS11 = W0_SS(11)
    W1SS11 = W1_SS(11)
    W0SS12 = W0_SS(12)
    W1SS12 = W1_SS(12)
    W0SS13 = W0_SS(13)
    W1SS13 = W1_SS(13)
    NI = mod(LRJ-LRI,2)
    if (NI == 0) then
      W0SS1 = -W0SS1
      W1SS1 = -W1SS1
      W0SS3 = -W0SS3
      W1SS3 = -W1SS3
      W0SS6 = -W0SS6
      W1SS6 = -W1SS6
      W0SS7 = -W0SS7
      W1SS7 = -W1SS7
      W0SS8 = -W0SS8
      W1SS8 = -W1SS8
      W0SS9 = -W0SS9
      W1SS9 = -W1SS9
      W0SS11 = -W0SS11
      W1SS11 = -W1SS11
      W0SS12 = -W0SS12
      W1SS12 = -W1SS12
      W0SS13 = -W0SS13
      W1SS13 = -W1SS13
    end if
    !-------------------------------------------------------------------
    ! SS(1-1)  Ar(01)-Bl(32)-
    if (JML == 1) then
      IWDL = JUST(LRI,LRI)
      IWDR = JUST(LRJ,LRI)
      do MPL=1,MTYPE
        VPLP_W0(MPL) = VPLPNEW_W0(MPL)*W0SS1
        VPLP_W1(MPL) = VPLPNEW_W1(MPL)*W1SS1
      end do
      do MPL=1,MHLP
        IWAL = LPNEW_LWEI(MPL)
        IWAR = LPNEW_RWEI(MPL)
        LP_LWEI(MPL) = IWALK_AD(JPADL,IpaeL,IWAL,IWDL)
        LP_RWEI(MPL) = IWALK_AD(JPAD,Ipae,IWAR,IWDR)
      end do
      call Ar_Bl_BR_EXT_AL_NEW(LIN,INTPOS,ISMA,1)
    end if
    ! SS(1-3)  Ar(13)-Bl(20)-
    if (JMR == 1) then
      IWDL = JUST(LRJ,LRI)
      IWDR = JUST(LRJ,LRJ)
      do MPL=1,MTYPE
        VPLP_W0(MPL) = VPLPNEW_W0(MPL)*W0SS3
        VPLP_W1(MPL) = VPLPNEW_W1(MPL)*W1SS3
      end do
      do MPL=1,MHLP
        IWAL = LPNEW_LWEI(MPL)
        IWAR = LPNEW_RWEI(MPL)
        LP_LWEI(MPL) = IWALK_AD(JPADL,IpaeL,IWAL,IWDL)
        LP_RWEI(MPL) = IWALK_AD(JPAD,Ipae,IWAR,IWDR)
      end do
      call Ar_Bl_BR_EXT_AL_NEW(LIN,INTPOS,ISMA,1)
    end if
    !-------------------------------------------------------------------
    ! SS(1-6)  (11)-Ar(23)-Bl(32)-
    do LRK=NORB_FRZ+1,LRI-1
      LMK = LSM_INN(LRK)
      if (Mul(LMK,LMI) /= JML) cycle
      IWDL = JUST(LRI,LRK)
      IWDR = JUST(LRJ,LRK)
      do MPL=1,MTYPE
        VPLP_W0(MPL) = VPLPNEW_W0(MPL)*W0SS6
        VPLP_W1(MPL) = VPLPNEW_W1(MPL)*W1SS6
      end do
      do MPL=1,MHLP
        IWAL = LPNEW_LWEI(MPL)
        IWAR = LPNEW_RWEI(MPL)
        LP_LWEI(MPL) = IWALK_AD(JPADL,IpaeL,IWAL,IWDL)
        LP_RWEI(MPL) = IWALK_AD(JPAD,Ipae,IWAR,IWDR)
      end do
      call Ar_Bl_BR_EXT_AL_NEW(LIN,INTPOS,ISMA,1)
    end do
    !-------------------------------------------------------------------
    do LRK=LRI+1,LRJ-1
      LMK = LSM_INN(LRK)
      if (Mul(LMK,LMI) /= JML) cycle
      ! SS(1-7)  Ar(13)-C'(21)-Bl(32)-
      IWDL = JUST(LRK,LRI)
      IWDR = JUST(LRJ,LRK)
      do MPL=1,MHLP
        IWAL = LPNEW_LWEI(MPL)
        IWAR = LPNEW_RWEI(MPL)
        LP_LWEI(MPL) = IWALK_AD(JPADL,IpaeL,IWAL,IWDL)
        LP_RWEI(MPL) = IWALK_AD(JPAD,Ipae,IWAR,IWDR)
      end do
      do MPL=1,MTYPE
        VPLP_W0(MPL) = -VPLPNEW_W0(MPL)*W0SS7
        VPLP_W1(MPL) = -VPLPNEW_W1(MPL)*W1SS7
      end do
      call Ar_Bl_BR_EXT_AL_NEW(LIN,INTPOS,ISMA,1)
      ! SS(1-8)  Ar(13)-C'(22)-Bl(31)-
      IWDL = JUST(LRK,LRI)
      IWDR = JUST(LRK,LRJ)
      do MPL=1,MHLP
        IWAL = LPNEW_LWEI(MPL)
        IWAR = LPNEW_RWEI(MPL)
        LP_LWEI(MPL) = IWALK_AD(JPADL,IpaeL,IWAL,IWDL)
        LP_RWEI(MPL) = IWALK_AD(JPAD,Ipae,IWAR,IWDR)
      end do
      do MPL=1,MTYPE
        VPLP_W0(MPL) = -VPLPNEW_W0(MPL)*W0SS8
        VPLP_W1(MPL) = -VPLPNEW_W1(MPL)*W1SS8
      end do
      call Ar_Bl_BR_EXT_AL_NEW(LIN,INTPOS,ISMA,1)
      ! SS(1-9)  Ar(23)-C'(11)-Bl(32)-
      IWDL = JUST(LRI,LRK)
      IWDR = JUST(LRJ,LRK)
      do MPL=1,MHLP
        IWAL = LPNEW_LWEI(MPL)
        IWAR = LPNEW_RWEI(MPL)
        LP_LWEI(MPL) = IWALK_AD(JPADL,IpaeL,IWAL,IWDL)
        LP_RWEI(MPL) = IWALK_AD(JPAD,Ipae,IWAR,IWDR)
      end do
      do MPL=1,MTYPE
        VPLP_W0(MPL) = -VPLPNEW_W0(MPL)*W0SS9
        VPLP_W1(MPL) = -VPLPNEW_W1(MPL)*W1SS9
      end do
      call Ar_Bl_BR_EXT_AL_NEW(LIN,INTPOS,ISMA,1)
    end do
    !-------------------------------------------------------------------
    do LRK=LRJ+1,NORB_DZ
      LMK = LSM_INN(LRK)
      if (Mul(LMK,LMI) /= JML) cycle
      ! SS(1-11) Ar(13)-Bl(31)-C"(22)-
      IWDL = JUST(LRK,LRI)
      IWDR = JUST(LRK,LRJ)
      do MPL=1,MHLP
        IWAL = LPNEW_LWEI(MPL)
        IWAR = LPNEW_RWEI(MPL)
        LP_LWEI(MPL) = IWALK_AD(JPADL,IpaeL,IWAL,IWDL)
        LP_RWEI(MPL) = IWALK_AD(JPAD,Ipae,IWAR,IWDR)
      end do
      do MPL=1,MTYPE
        VPLP_W0(MPL) = VPLPNEW_W0(MPL)*W0SS11
        VPLP_W1(MPL) = VPLPNEW_W1(MPL)*W1SS11
      end do
      call Ar_Bl_BR_EXT_AL_NEW(LIN,INTPOS,ISMA,1)
      ! SS(1-12) Ar(13)-Bl(32)-C"(21)-
      IWDL = JUST(LRK,LRI)
      IWDR = JUST(LRJ,LRK)
      do MPL=1,MHLP
        IWAL = LPNEW_LWEI(MPL)
        IWAR = LPNEW_RWEI(MPL)
        LP_LWEI(MPL) = IWALK_AD(JPADL,IpaeL,IWAL,IWDL)
        LP_RWEI(MPL) = IWALK_AD(JPAD,Ipae,IWAR,IWDR)
      end do
      do MPL=1,MTYPE
        VPLP_W0(MPL) = VPLPNEW_W0(MPL)*W0SS12
        VPLP_W1(MPL) = VPLPNEW_W1(MPL)*W1SS12
      end do
      call Ar_Bl_BR_EXT_AL_NEW(LIN,INTPOS,ISMA,1)
      ! SS(1-13) Ar(23)-Bl(31)-C"(12)-
      IWDL = JUST(LRI,LRK)
      IWDR = JUST(LRK,LRJ)
      do MPL=1,MHLP
        IWAL = LPNEW_LWEI(MPL)
        IWAR = LPNEW_RWEI(MPL)
        LP_LWEI(MPL) = IWALK_AD(JPADL,IpaeL,IWAL,IWDL)
        LP_RWEI(MPL) = IWALK_AD(JPAD,Ipae,IWAR,IWDR)
      end do
      do MPL=1,MTYPE
        VPLP_W0(MPL) = VPLPNEW_W0(MPL)*W0SS13
        VPLP_W1(MPL) = VPLPNEW_W1(MPL)*W1SS13
      end do
      call Ar_Bl_BR_EXT_AL_NEW(LIN,INTPOS,ISMA,1)
    end do
    !-------------------------------------------------------------------
  end do
end do

end subroutine SS_ARBL_ACT_BR_SGT0
