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

subroutine SDD_Ar_ACT_BlBL_SGT0(LIN,LRA)
! SD1(8-1)    Ar(01)-
! SD1(8-2)    Ar(23)-
! SD1(8-3)    Ar(13)-C'(21)-
! SD1(8-4)    Ar(23)-C'(11)-

use gugaci_global, only: iml, imr, intind_ijka, ipae, ipael, jml, jmr, jpad, jpadl, jud, just, lp_lwei, lp_rwei, lpnew_lwei, &
                         lpnew_rwei, lsm_inn, mhlp, mtype, norb_dz, norb_frz, vplp_w0, vplp_w1, vplpnew_w0, vplpnew_w1, w0_sd1, &
                         w1_sd1
use Symmetry_Info, only: Mul
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: lin, lra
integer(kind=iwp) :: ijk, intpos, isma, iwal, iwar, iwdl, iwdr, lmi, lmij, lmj, lri, lrj, mpl, ni
real(kind=wp) :: w0sd1, w0sd2, w0sd3, w0sd4, w1sd1, w1sd2, w1sd3, w1sd4
integer(kind=iwp), external :: iwalk_ad

ISMA = Mul(IML,IMR)
do LRI=NORB_FRZ+1,NORB_DZ
  LMI = LSM_INN(LRI)
  W0SD1 = W0_SD1(1)
  W1SD1 = W1_SD1(1)
  W0SD2 = W0_SD1(2)
  W1SD2 = W1_SD1(2)
  W0SD3 = W0_SD1(3)
  W1SD3 = W1_SD1(3)
  W0SD4 = W0_SD1(4)
  W1SD4 = W1_SD1(4)
  NI = mod(NORB_DZ-LRI,2)
  if (NI == 1) then
    W0SD1 = -W0SD1
    W1SD1 = -W1SD1
    W0SD2 = -W0SD2
    W1SD2 = -W1SD2
    W0SD3 = -W0SD3
    W1SD3 = -W1SD3
    W0SD4 = -W0SD4
    W1SD4 = -W1SD4
  end if
  ! SD1(8-1)    Ar(01)-
  if ((JML == 1) .and. (JMR == LMI)) then
    IWDL = JUST(LRI,LRI)
    IWDR = JUD(LRI)
    do MPL=1,MHLP
      IWAL = LPNEW_LWEI(MPL)
      IWAR = LPNEW_RWEI(MPL)
      LP_LWEI(MPL) = IWALK_AD(JPADL,IPAEL,IWAL,IWDL)
      LP_RWEI(MPL) = IWALK_AD(JPAD,IPAE,IWAR,IWDR)
    end do
    do MPL=1,MTYPE
      VPLP_W0(MPL) = VPLPNEW_W0(MPL)*W0SD1
      VPLP_W1(MPL) = VPLPNEW_W1(MPL)*W1SD1
    end do
    IJK = LRI-NORB_FRZ+LRA
    INTPOS = INTIND_IJKA(IJK)
    call Ar_Bl_BL_EXT_AR_NEW(LIN,INTPOS,ISMA,1)
  end if
  do LRJ=NORB_FRZ+1,LRI-1
    LMJ = LSM_INN(LRJ)
    LMIJ = Mul(LMI,LMJ)
    if (JML /= LMIJ) cycle
    if (JMR == LMJ) then
      ! SD1(8-2)    (11)Ar(23)-
      IWDL = JUST(LRI,LRJ)
      IWDR = JUD(LRJ)
      do MPL=1,MHLP
        IWAL = LPNEW_LWEI(MPL)
        IWAR = LPNEW_RWEI(MPL)
        LP_LWEI(MPL) = IWALK_AD(JPADL,IPAEL,IWAL,IWDL)
        LP_RWEI(MPL) = IWALK_AD(JPAD,IPAE,IWAR,IWDR)
      end do
      do MPL=1,MTYPE
        VPLP_W0(MPL) = VPLPNEW_W0(MPL)*W0SD2
        VPLP_W1(MPL) = VPLPNEW_W1(MPL)*W1SD2
      end do
      IJK = LRI-NORB_FRZ+LRA
      INTPOS = INTIND_IJKA(IJK)
      call Ar_Bl_BL_EXT_AR_NEW(LIN,INTPOS,ISMA,1)
    end if
  end do
  ! SD1(8-3)    Ar(13)-C'(21)-
  do LRJ=LRI+1,NORB_DZ
    LMJ = LSM_INN(LRJ)
    LMIJ = Mul(LMI,LMJ)
    if (JML /= LMIJ) cycle
    if (JMR == LMJ) then
      IWDL = JUST(LRJ,LRI)
      IWDR = JUD(LRJ)
      do MPL=1,MHLP
        IWAL = LPNEW_LWEI(MPL)
        IWAR = LPNEW_RWEI(MPL)
        LP_LWEI(MPL) = IWALK_AD(JPADL,IPAEL,IWAL,IWDL)
        LP_RWEI(MPL) = IWALK_AD(JPAD,IPAE,IWAR,IWDR)
      end do
      do MPL=1,MTYPE
        VPLP_W0(MPL) = -VPLPNEW_W0(MPL)*W0SD3
        VPLP_W1(MPL) = -VPLPNEW_W1(MPL)*W1SD3
      end do
      IJK = LRI-NORB_FRZ+LRA
      INTPOS = INTIND_IJKA(IJK)
      call Ar_Bl_BL_EXT_AR_NEW(LIN,INTPOS,ISMA,1)
      ! SD1(8-4)    Ar(23)-C'(11)-
      IWDL = JUST(LRI,LRJ)
      IWDR = JUD(LRJ)
      do MPL=1,MHLP
        IWAL = LPNEW_LWEI(MPL)
        IWAR = LPNEW_RWEI(MPL)
        LP_LWEI(MPL) = IWALK_AD(JPADL,IPAEL,IWAL,IWDL)
        LP_RWEI(MPL) = IWALK_AD(JPAD,IPAE,IWAR,IWDR)
      end do
      do MPL=1,MTYPE
        VPLP_W0(MPL) = -VPLPNEW_W0(MPL)*W0SD4
        VPLP_W1(MPL) = -VPLPNEW_W1(MPL)*W1SD4
      end do
      IJK = LRI-NORB_FRZ+LRA
      INTPOS = INTIND_IJKA(IJK)
      call Ar_Bl_BL_EXT_AR_NEW(LIN,INTPOS,ISMA,1)
    end if
  end do
end do

end subroutine SDD_Ar_ACT_BlBL_SGT0
