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

subroutine TTDD_Ar_ACT_BlBL_SGT0(LIN,LRA)
! T1D1(15-1)  (11)Ar(13)-
! T1D1(15-1)  Ar(13)-C'(11)-

use gugaci_global, only: iml, imr, intind_ijka, ipae, ipael, jml, jmr, jpad, jpadl, jud, just, lp_lwei, lp_rwei, lpnew_lwei, &
                         lpnew_rwei, lsm_inn, mhlp, mtype, norb_dz, norb_frz, vplp_w0, vplp_w1, vplpnew_w0, vplpnew_w1, w0_t1d1, &
                         w1_t1d1
use Symmetry_Info, only: Mul
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: lin, lra
integer(kind=iwp) :: ijk, intpos, isma, iwal, iwar, iwdl, iwdr, lmi, lmij, lmj, lri, lrj, mpl
real(kind=wp) :: w0td1, w1td1
integer(kind=iwp), external :: iwalk_ad

ISMA = Mul(IML,IMR)
do LRI=NORB_FRZ+1,NORB_DZ
  LMI = LSM_INN(LRI)
  W0TD1 = W0_T1D1(1)
  W1TD1 = W1_T1D1(1)
  if (mod(NORB_DZ-LRI,2) == 1) then
    W0TD1 = -W0TD1
    W1TD1 = -W1TD1
  end if
  do LRJ=NORB_FRZ+1,LRI-1
    ! T1D1(15-1)  (11)Ar(13)-
    LMJ = LSM_INN(LRJ)
    LMIJ = Mul(LMI,LMJ)
    if ((JML == LMIJ) .and. (JMR == LMJ)) then
      IWDL = JUST(LRJ,LRI)
      IWDR = JUD(LRJ)
      do MPL=1,MHLP
        IWAL = LPNEW_LWEI(MPL)
        IWAR = LPNEW_RWEI(MPL)
        LP_LWEI(MPL) = IWALK_AD(JPADL,IPAEL,IWAL,IWDL)
        LP_RWEI(MPL) = IWALK_AD(JPAD,IPAE,IWAR,IWDR)
      end do
      do MPL=1,MTYPE
        VPLP_W0(MPL) = VPLPNEW_W0(MPL)*W0TD1
        VPLP_W1(MPL) = VPLPNEW_W1(MPL)*W1TD1
      end do
      IJK = LRI-NORB_FRZ+LRA
      INTPOS = INTIND_IJKA(IJK)
      call Ar_Bl_BL_EXT_AR_NEW(LIN,INTPOS,ISMA,1)
    end if
  end do
  do LRJ=LRI+1,NORB_DZ
    ! T1D1(15-1)  Ar(13)-C'(11)-
    LMJ = LSM_INN(LRJ)
    LMIJ = Mul(LMI,LMJ)
    if ((JML == LMIJ) .and. (JMR == LMJ)) then
      IWDL = JUST(LRI,LRJ)
      IWDR = JUD(LRJ)
      do MPL=1,MHLP
        IWAL = LPNEW_LWEI(MPL)
        IWAR = LPNEW_RWEI(MPL)
        LP_LWEI(MPL) = IWALK_AD(JPADL,IPAEL,IWAL,IWDL)
        LP_RWEI(MPL) = IWALK_AD(JPAD,IPAE,IWAR,IWDR)
      end do
      do MPL=1,MTYPE
        VPLP_W0(MPL) = -VPLPNEW_W0(MPL)*W0TD1
        VPLP_W1(MPL) = -VPLPNEW_W1(MPL)*W1TD1
      end do
      IJK = LRI-NORB_FRZ+LRA
      INTPOS = INTIND_IJKA(IJK)
      call Ar_Bl_BL_EXT_AR_NEW(LIN,INTPOS,ISMA,1)
    end if
  end do
end do

end subroutine TTDD_Ar_ACT_BlBL_SGT0
