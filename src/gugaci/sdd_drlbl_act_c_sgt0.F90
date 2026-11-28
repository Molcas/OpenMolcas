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

subroutine SDD_DrlBl_ACT_C_SGT0(LIN)
! SD1(8-9)  Drl(33)-BL(01)-
! SD1(8-10) Drl(11)-BL(23)-
! SD1(8-11) (11)Drl(33)-BL(23)-
! SD1(8-11) Drl(33)-C"(11)-BL(23)-
! SD1(8-12) Drl(33)-BL(13)-C'(21)-
! SD1(8-13) Drl(33)-BL(23)-C'(11)-

use gugaci_global, only: ipae, ipael, jml, jmr, jpad, jpadl, jud, just, lp_lwei, lp_rwei, lpnew_lwei, lpnew_rwei, lsm_inn, mhlp, &
                         mtype, norb_dz, norb_frz, vplp_w0, vplp_w1, vplpnew_w0, vplpnew_w1, w0_sd1, w1_sd1
use Symmetry_Info, only: Mul
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: lin
integer(kind=iwp) :: iwal, iwar, iwdl, iwdr, lmi, lmj, lmk, lri, lrj, lrk, mpl
real(kind=wp) :: w0sd10, w0sd11, w0sd12, w0sd13, w0sd9, w1sd10, w1sd11, w1sd12, w1sd13, w1sd9
integer(kind=iwp), external :: iwalk_ad

do LRI=NORB_FRZ+1,NORB_DZ
  LMI = LSM_INN(LRI)
  if ((JML /= 1) .or. (JMR /= LMI)) cycle
  W0SD9 = W0_SD1(9)
  W1SD9 = W1_SD1(9)
  if (mod(NORB_DZ-LRI,2) == 1) then
    W0SD9 = -W0SD9
    W1SD9 = -W1SD9
  end if
  do LRK=1,LRI-1
    ! SD1(8-9)    Drl(33)-BL(01)-
    IWDL = JUST(LRI,LRI)
    IWDR = JUD(LRI)
    do MPL=1,MHLP
      IWAL = LPNEW_LWEI(MPL)
      IWAR = LPNEW_RWEI(MPL)
      LP_LWEI(MPL) = IWALK_AD(JPADL,IPAEL,IWAL,IWDL)
      LP_RWEI(MPL) = IWALK_AD(JPAD,IPAE,IWAR,IWDR)
    end do
    do MPL=1,MTYPE
      VPLP_W0(MPL) = VPLPNEW_W0(MPL)*W0SD9
      VPLP_W1(MPL) = VPLPNEW_W1(MPL)*W1SD9
    end do
    call Drl_BL_EXT_AR_NEW(LIN,LRK,LRI)
  end do
end do
do LRI=NORB_FRZ+1,NORB_DZ
  LMI = LSM_INN(LRI)
  do LRJ=LRI+1,NORB_DZ
    LMJ = LSM_INN(LRJ)
    W0SD10 = W0_SD1(10)
    W1SD10 = W1_SD1(10)
    W0SD11 = W0_SD1(11)
    W1SD11 = W1_SD1(11)
    W0SD12 = W0_SD1(12)
    W1SD12 = W1_SD1(12)
    W0SD13 = W0_SD1(13)
    W1SD13 = W1_SD1(13)
    if (mod(NORB_DZ-LRJ,2) == 1) then
      W0SD10 = -W0SD10
      W1SD10 = -W1SD10
      W0SD11 = -W0SD11
      W1SD11 = -W1SD11
    end if
    if (mod(NORB_DZ-LRI,2) == 1) then
      W0SD12 = -W0SD12
      W1SD12 = -W1SD12
      W0SD13 = -W0SD13
      W1SD13 = -W1SD13
    end if
    ! SD1(8-10) Drl(11)-BL(23)-
    if ((JML == Mul(LMI,LMJ)) .and. (JMR == LMI)) then
      IWDL = JUST(LRJ,LRI)
      IWDR = JUD(LRI)
      do MPL=1,MHLP
        IWAL = LPNEW_LWEI(MPL)
        IWAR = LPNEW_RWEI(MPL)
        LP_LWEI(MPL) = IWALK_AD(JPADL,IPAEL,IWAL,IWDL)
        LP_RWEI(MPL) = IWALK_AD(JPAD,IPAE,IWAR,IWDR)
      end do
      do MPL=1,MTYPE
        VPLP_W0(MPL) = VPLPNEW_W0(MPL)*W0SD10
        VPLP_W1(MPL) = VPLPNEW_W1(MPL)*W1SD10
      end do
      call Drl_BL_EXT_AR_NEW(LIN,LRI,LRJ)
    end if
    do LRK=1,LRI-1
      LMK = LSM_INN(LRK)
      ! SD1(8-12) Drl(33)-BL(13)-C'(21)-
      if ((JML == Mul(LMI,LMJ)) .and. (JMR == LMJ)) then
        IWDL = JUST(LRJ,LRI)
        IWDR = JUD(LRJ)
        do MPL=1,MHLP
          IWAL = LPNEW_LWEI(MPL)
          IWAR = LPNEW_RWEI(MPL)
          LP_LWEI(MPL) = IWALK_AD(JPADL,IPAEL,IWAL,IWDL)
          LP_RWEI(MPL) = IWALK_AD(JPAD,IPAE,IWAR,IWDR)
        end do
        do MPL=1,MTYPE
          VPLP_W0(MPL) = -VPLPNEW_W0(MPL)*W0SD12
          VPLP_W1(MPL) = -VPLPNEW_W1(MPL)*W1SD12
        end do
        call Drl_BL_EXT_AR_NEW(LIN,LRK,LRI)
        ! SD1(8-13) Drl(33)-BL(23)-C'(11)-
        IWDL = JUST(LRI,LRJ)
        IWDR = JUD(LRJ)
        do MPL=1,MHLP
          IWAL = LPNEW_LWEI(MPL)
          IWAR = LPNEW_RWEI(MPL)
          LP_LWEI(MPL) = IWALK_AD(JPADL,IPAEL,IWAL,IWDL)
          LP_RWEI(MPL) = IWALK_AD(JPAD,IPAE,IWAR,IWDR)
        end do
        do MPL=1,MTYPE
          VPLP_W0(MPL) = -VPLPNEW_W0(MPL)*W0SD13
          VPLP_W1(MPL) = -VPLPNEW_W1(MPL)*W1SD13
        end do
        call Drl_BL_EXT_AR_NEW(LIN,LRK,LRI)
      end if
      if ((JML == Mul(LMI,LMJ)) .and. (JMR == LMI)) then
        ! SD1(8-11) Drl(33)-C"(11)-BL(23)-
        do MPL=1,MTYPE
          VPLP_W0(MPL) = VPLPNEW_W0(MPL)*W0SD11
          VPLP_W1(MPL) = VPLPNEW_W1(MPL)*W1SD11   !?????????
        end do
        IWDL = JUST(LRJ,LRI)
        IWDR = JUD(LRI)
        do MPL=1,MHLP
          IWAL = LPNEW_LWEI(MPL)
          IWAR = LPNEW_RWEI(MPL)
          LP_LWEI(MPL) = IWALK_AD(JPADL,IPAEL,IWAL,IWDL)
          LP_RWEI(MPL) = IWALK_AD(JPAD,IPAE,IWAR,IWDR)
        end do
        call Drl_BL_EXT_AR_NEW(LIN,LRK,LRJ)
      end if
    end do
    do LRK=NORB_FRZ+1,LRI-1
      LMK = LSM_INN(LRK)
      ! SD1(8-11) (11)Drl(33)-BL(23)-
      if ((JML == Mul(LMK,LMJ)) .and. (JMR == LMK)) then
        IWDL = JUST(LRJ,LRK)
        IWDR = JUD(LRK)
        do MPL=1,MHLP
          IWAL = LPNEW_LWEI(MPL)
          IWAR = LPNEW_RWEI(MPL)
          LP_LWEI(MPL) = IWALK_AD(JPADL,IPAEL,IWAL,IWDL)
          LP_RWEI(MPL) = IWALK_AD(JPAD,IPAE,IWAR,IWDR)
        end do
        do MPL=1,MTYPE
          VPLP_W0(MPL) = VPLPNEW_W0(MPL)*W0SD11
          VPLP_W1(MPL) = VPLPNEW_W1(MPL)*W1SD11
        end do
        call Drl_BL_EXT_AR_NEW(LIN,LRI,LRJ)
      end if
    end do
  end do
end do

end subroutine SDD_DrlBl_ACT_C_SGT0
