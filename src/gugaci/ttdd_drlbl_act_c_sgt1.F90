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

subroutine TTDD_DrlBL_ACT_C_SGT1(LIN)
! T1D1(15-4)  Drl(11)-BL(13)-
! T1D1(15-5)  (11)Drl(33)-BL(13)-
! T1D1(15-5)  Drl(33)-C"(11)-BL(13)-
! T1D1(15-5)  Drl(33)-BL(13)-C'(11)-

use gugaci_global, only: ipae, ipael, jml, jmr, jpad, jpadl, jud, just, lp_lwei, lp_rwei, lpnew_lwei, lpnew_rwei, lsm_inn, mhlp, &
                         mtype, norb_dz, norb_frz, vplp_w0, vplp_w1, vplpnew_w0, vplpnew_w1, w0_t1d1, w1_t1d1
use Symmetry_Info, only: Mul
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: lin
integer(kind=iwp) :: iwal, iwar, iwdl, iwdr, lmi, lmj, lri, lrj, lrk, mpl
real(kind=wp) :: w0td4, w0td5, w1td4, w1td5
integer(kind=iwp), external :: iwalk_ad

do LRI=NORB_FRZ+1,NORB_DZ
  LMI = LSM_INN(LRI)
  do LRJ=LRI+1,NORB_DZ
    LMJ = LSM_INN(LRJ)
    if ((JML == Mul(LMI,LMJ)) .and. (JMR == LMI)) then
      IWDL = JUST(LRI,LRJ)
      IWDR = JUD(LRI)
      W0TD4 = W0_T1D1(4)
      W1TD4 = W1_T1D1(4)
      W0TD5 = W0_T1D1(5)
      W1TD5 = W1_T1D1(5)
      if (mod(NORB_DZ-LRJ,2) == 1) then
        W0TD4 = -W0TD4
        W1TD4 = -W1TD4
        W0TD5 = -W0TD5
        W1TD5 = -W1TD5
      end if
      ! T1D1(15-4)  Drl(11)-BL(13)-
      ! T1D1(15-5)  (11)Drl(33)-BL(13)-
      do MPL=1,MTYPE
        VPLP_W0(MPL) = VPLPNEW_W0(MPL)*W0TD4
        VPLP_W1(MPL) = VPLPNEW_W1(MPL)*W1TD4
      end do
      do MPL=1,MHLP
        IWAL = LPNEW_LWEI(MPL)
        IWAR = LPNEW_RWEI(MPL)
        LP_LWEI(MPL) = IWALK_AD(JPADL,IPAEL,IWAL,IWDL)
        LP_RWEI(MPL) = IWALK_AD(JPAD,IPAE,IWAR,IWDR)
      end do
      call Drl_BL_EXT_AR_NEW(LIN,LRI,LRJ)

      do MPL=1,MTYPE
        VPLP_W0(MPL) = VPLPNEW_W0(MPL)*W0TD5
        VPLP_W1(MPL) = VPLPNEW_W1(MPL)*W1TD5
      end do
      do LRK=1,LRI-1
        ! T1D1(15-5)  Drl(33)-C"(11)-BL(13)-
        do MPL=1,MHLP
          IWAL = LPNEW_LWEI(MPL)
          IWAR = LPNEW_RWEI(MPL)
          LP_LWEI(MPL) = IWALK_AD(JPADL,IPAEL,IWAL,IWDL)
          LP_RWEI(MPL) = IWALK_AD(JPAD,IPAE,IWAR,IWDR)
        end do
        call Drl_BL_EXT_AR_NEW(LIN,LRK,LRJ)
      end do
      ! T1D1(15-5)  (11)Drl(33)-BL(13)-
      do LRK=LRI+1,LRJ-1
        do MPL=1,MHLP
          IWAL = LPNEW_LWEI(MPL)
          IWAR = LPNEW_RWEI(MPL)
          LP_LWEI(MPL) = IWALK_AD(JPADL,IPAEL,IWAL,IWDL)
          LP_RWEI(MPL) = IWALK_AD(JPAD,IPAE,IWAR,IWDR)
        end do
        call Drl_BL_EXT_AR_NEW(LIN,LRK,LRJ)
      end do
    end if
    W0TD5 = W0_T1D1(5)
    W1TD5 = W1_T1D1(5)
    if (mod(NORB_DZ-LRI,2) == 0) then
      W0TD5 = -W0TD5
      W1TD5 = -W1TD5
    end if
    if ((JML == Mul(LMI,LMJ)) .and. (JMR == LMJ)) then
      do MPL=1,MTYPE
        VPLP_W0(MPL) = VPLPNEW_W0(MPL)*W0TD5
        VPLP_W1(MPL) = VPLPNEW_W1(MPL)*W1TD5
      end do
      ! T1D1(15-5)  Drl(33)-BL(13)-C'(11)-
      do LRK=1,LRI-1
        IWDL = JUST(LRI,LRJ)
        IWDR = JUD(LRJ)
        do MPL=1,MHLP
          IWAL = LPNEW_LWEI(MPL)
          IWAR = LPNEW_RWEI(MPL)
          LP_LWEI(MPL) = IWALK_AD(JPADL,IPAEL,IWAL,IWDL)
          LP_RWEI(MPL) = IWALK_AD(JPAD,IPAE,IWAR,IWDR)
        end do
        call Drl_BL_EXT_AR_NEW(LIN,LRK,LRI)
      end do
    end if
  end do
end do

end subroutine TTDD_DrlBL_ACT_C_SGT1
