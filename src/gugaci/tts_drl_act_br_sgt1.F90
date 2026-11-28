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

subroutine TTS_Drl_ACT_BR_SGT1(LIN,LRA)
! T1S(5-5)   (11)Drl(12)-
! T1S(5-6)   Drl(12)-C"(12)-
! T1S(5-7)   Drl(12)-C"(11)-

use gugaci_global, only: ipae, ipael, jml, jmr, jpad, jpadl, just, lp_lwei, lp_rwei, lpnew_lwei, lpnew_rwei, lsm_inn, mhlp, mtype, &
                         norb_dz, norb_frz, vplp_w0, vplp_w1, vplpnew_w1, w1_t1s
use Symmetry_Info, only: Mul
use Constants, only: Zero
use Definitions, only: iwp

implicit none
integer(kind=iwp), intent(in) :: lin, lra
integer(kind=iwp) :: iwal, iwar, iwdl, iwdr, lmi, lmj, lri, lrj, mpl
integer(kind=iwp), external :: iwalk_ad

do LRI=NORB_FRZ+1,NORB_DZ
  LMI = LSM_INN(LRI)
  do LRJ=LRI+1,NORB_DZ
    LMJ = LSM_INN(LRJ)
    if ((JML /= Mul(LMI,LMJ)) .or. (JMR /= Mul(LMI,LMJ))) cycle
    ! T1S(5-5)   (11)Drl(12)-
    IWDL = JUST(LRI,LRJ)
    IWDR = JUST(LRJ,LRI)
    do MPL=1,MHLP
      IWAL = LPNEW_LWEI(MPL)
      IWAR = LPNEW_RWEI(MPL)
      LP_LWEI(MPL) = IWALK_AD(JPADL,IPAEL,IWAL,IWDL)
      LP_RWEI(MPL) = IWALK_AD(JPAD,IPAE,IWAR,IWDR)
    end do
    do MPL=1,MTYPE
      VPLP_W0(MPL) = Zero
      VPLP_W1(MPL) = VPLPNEW_W1(MPL)*W1_T1S(5)
    end do
    call Drl_BR_EXT_AL_NEW(LIN,LRJ,LRA)
    ! T1S(5-6)   Drl(11)-C"(12)-
    IWDL = JUST(LRI,LRJ)
    IWDR = JUST(LRJ,LRI)
    do MPL=1,MHLP
      IWAL = LPNEW_LWEI(MPL)
      IWAR = LPNEW_RWEI(MPL)
      LP_LWEI(MPL) = IWALK_AD(JPADL,IPAEL,IWAL,IWDL)
      LP_RWEI(MPL) = IWALK_AD(JPAD,IPAE,IWAR,IWDR)
    end do
    do MPL=1,MTYPE
      VPLP_W0(MPL) = Zero
      VPLP_W1(MPL) = VPLPNEW_W1(MPL)*W1_T1S(6)
    end do
    call Drl_BR_EXT_AL_NEW(LIN,LRI,LRA)
    ! T1S(5-7)   Drl(12)-C"(11)-
    IWDL = JUST(LRI,LRJ)
    IWDR = IWDL
    do MPL=1,MHLP
      IWAL = LPNEW_LWEI(MPL)
      IWAR = LPNEW_RWEI(MPL)
      LP_LWEI(MPL) = IWALK_AD(JPADL,IPAEL,IWAL,IWDL)
      LP_RWEI(MPL) = IWALK_AD(JPAD,IPAE,IWAR,IWDR)
    end do
    do MPL=1,MTYPE
      VPLP_W0(MPL) = Zero
      VPLP_W1(MPL) = VPLPNEW_W1(MPL)*W1_T1S(7)
    end do
    call Drl_BR_EXT_AL_NEW(LIN,LRI,LRA)
  end do
end do

end subroutine TTS_Drl_ACT_BR_SGT1
