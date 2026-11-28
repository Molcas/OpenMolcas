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

subroutine TTTT_Drl_ACT_BL_SGT1(LIN,LRA)
! T1T1(12-2)  (11)Drl(11)-
! T1T1(12-2)  Drl(11)-C"(11)-
! T1T1(12-3)  (11)Drl(33)-
! T1T1(12-3)  (11)Drl(33)-C"(11)-
! T1T1(12-3)  Drl(33)-C"(11)-C"(11)-

use gugaci_global, only: ipae, ipael, jml, jmr, jpad, jpadl, just, lp_lwei, lp_rwei, lpnew_lwei, lpnew_rwei, lsm_inn, mhlp, mtype, &
                         norb_dz, norb_frz, vplp_w0, vplp_w1, vplpnew_w0, vplpnew_w1, w0_t1t1, w1_t1t1
use Symmetry_Info, only: Mul
use Definitions, only: iwp

implicit none
integer(kind=iwp), intent(in) :: lin, lra
integer(kind=iwp) :: iwal, iwar, iwdl, iwdr, lmi, lmij, lmj, lri, lrj, lrk, mpl
integer(kind=iwp), external :: iwalk_ad

if (JML /= JMR) return
do LRI=NORB_FRZ+1,NORB_DZ
  LMI = LSM_INN(LRI)
  do LRJ=LRI+1,NORB_DZ
    LMJ = LSM_INN(LRJ)
    LMIJ = Mul(LMI,LMJ)
    if (JML /= LMIJ) cycle
    ! T1T1(12-2)  (11)Drl(11)-
    ! T1T1(12-2)  Drl(11)-C"(11)-
    do MPL=1,MTYPE
      VPLP_W0(MPL) = VPLPNEW_W0(MPL)*W0_T1T1(2)
      VPLP_W1(MPL) = VPLPNEW_W1(MPL)*W1_T1T1(2)
    end do
    IWDL = JUST(LRI,LRJ)
    IWDR = IWDL
    do MPL=1,MHLP
      IWAL = LPNEW_LWEI(MPL)
      IWAR = LPNEW_RWEI(MPL)
      LP_LWEI(MPL) = IWALK_AD(JPADL,IPAEL,IWAL,IWDL)
      LP_RWEI(MPL) = IWALK_AD(JPAD,IPAE,IWAR,IWDR)
    end do
    call Drl_BL_EXT_AR_NEW(LIN,LRI,LRA)
    call Drl_BL_EXT_AR_NEW(LIN,LRJ,LRA)
    ! T1T1(12-3)  (11)Drl(33)-
    ! T1T1(12-3)  (11)Drl(33)-C"(11)-
    ! T1T1(12-3)  Drl(33)-C"(11)-C"(11)-
    do MPL=1,MTYPE
      VPLP_W0(MPL) = VPLPNEW_W0(MPL)*W0_T1T1(3)
      VPLP_W1(MPL) = VPLPNEW_W1(MPL)*W1_T1T1(3)
    end do
    if (LRA > NORB_DZ) then
      call Drl_BL_SUM_AR_new(LIN,LRI,LRJ,LRA)
    else
      do LRK=1,NORB_DZ
        if (LRK == LRI) cycle
        if (LRK == LRJ) cycle
        call Drl_BL_EXT_AR_NEW(LIN,LRK,LRA)
      end do
    end if
  end do
end do

end subroutine TTTT_Drl_ACT_BL_SGT1
