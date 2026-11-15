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

subroutine SDD_ABB_ACT_C_SGT0(LIN)
!SD1(8-5)    Ar(13)-Br(23)-BR(31)-
!SD1(8-6)    Ar(23)-Br(13)-BR(31)-
!SD1(8-7)    Ar(13)-Bl(31)-BL(23)-
!SD1(8-8)    Ar(23)-Bl(31)-BL(13)-

use gugaci_global, only: iml, imr, intind_ijka, ipae, ipael, jml, jmr, jpad, jpadl, jud, just, lp_lwei, lp_rwei, lpnew_lwei, &
                         lpnew_rwei, lsm_inn, mhlp, mtype, ngw2, ngw3, norb_dz, norb_frz, vplp_w0, vplp_w1, vplpnew_w0, &
                         vplpnew_w1, w0_sd1, w1_sd1
use Symmetry_Info, only: Mul
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: lin
integer(kind=iwp) :: ijk, intpos, isma, iwal, iwar, iwdl, iwdr, lmi, lmij, lmj, lmk, lri, lrj, lrk, mpl, ni
real(kind=wp) :: w0sd5, w0sd6, w0sd7, w0sd8, w1sd5, w1sd6, w1sd7, w1sd8
integer(kind=iwp), external :: iwalk_ad

ISMA = Mul(IML,IMR)
do LRI=NORB_FRZ+1,NORB_DZ
  LMI = LSM_INN(LRI)
  do LRJ=LRI+1,NORB_DZ
    LMJ = LSM_INN(LRJ)
    LMIJ = Mul(LMI,LMJ)
    do LRK=LRJ+1,NORB_DZ
      LMK = LSM_INN(LRK)
      W0SD5 = W0_SD1(5)
      W1SD5 = W1_SD1(5)
      W0SD6 = W0_SD1(6)
      W1SD6 = W1_SD1(6)
      W0SD7 = W0_SD1(7)
      W1SD7 = W1_SD1(7)
      W0SD8 = W0_SD1(8)
      W1SD8 = W1_SD1(8)
      NI = mod(LRJ-LRI+NORB_DZ-LRK,2)
      if (NI == 0) then
        W0SD5 = -W0SD5
        W1SD5 = -W1SD5
        W0SD6 = -W0SD6
        W1SD6 = -W1SD6
        W0SD7 = -W0SD7
        W1SD7 = -W1SD7
        W0SD8 = -W0SD8
        W1SD8 = -W1SD8
      end if
      IJK = LRI-NORB_FRZ+NGW2(LRJ-NORB_FRZ)+NGW3(LRK-NORB_FRZ)
      INTPOS = INTIND_IJKA(IJK)

      if ((JML == LMIJ) .and. (JMR == LMK)) then
        ! SD1(8-5)    Ar(13)-Br(23)-BR(31)-
        IWDL = JUST(LRJ,LRI)
        IWDR = JUD(LRK)
        do MPL=1,MHLP
          IWAL = LPNEW_LWEI(MPL)
          IWAR = LPNEW_RWEI(MPL)
          LP_LWEI(MPL) = IWALK_AD(JPADL,IPAEL,IWAL,IWDL)
          LP_RWEI(MPL) = IWALK_AD(JPAD,IPAE,IWAR,IWDR)
        end do
        do MPL=1,MTYPE
          VPLP_W0(MPL) = VPLPNEW_W0(MPL)*W0SD5
          VPLP_W1(MPL) = VPLPNEW_W1(MPL)*W1SD5
        end do
        call Ar_Br_Br_EXT_AR_NEW(LIN,INTPOS,ISMA)
        ! SD1(8-6)    Ar(23)-Br(13)-BR(31)-
        IWDL = JUST(LRI,LRJ)
        IWDR = JUD(LRK)
        do MPL=1,MHLP
          IWAL = LPNEW_LWEI(MPL)
          IWAR = LPNEW_RWEI(MPL)
          LP_LWEI(MPL) = IWALK_AD(JPADL,IPAEL,IWAL,IWDL)
          LP_RWEI(MPL) = IWALK_AD(JPAD,IPAE,IWAR,IWDR)
        end do
        do MPL=1,MTYPE
          VPLP_W0(MPL) = VPLPNEW_W0(MPL)*W0SD6
          VPLP_W1(MPL) = VPLPNEW_W1(MPL)*W1SD6
        end do
        call Ar_Br_Br_EXT_AR_NEW(LIN,INTPOS,ISMA)
      end if
      ! SD1(8-7)    Ar(13)-Bl(31)-BL(23)-
      if ((JML == Mul(LMI,LMK)) .and. (JMR == LMJ)) then
        IWDL = JUST(LRK,LRI)
        IWDR = JUD(LRJ)
        do MPL=1,MHLP
          IWAL = LPNEW_LWEI(MPL)
          IWAR = LPNEW_RWEI(MPL)
          LP_LWEI(MPL) = IWALK_AD(JPADL,IPAEL,IWAL,IWDL)
          LP_RWEI(MPL) = IWALK_AD(JPAD,IPAE,IWAR,IWDR)
        end do
        do MPL=1,MTYPE
          VPLP_W0(MPL) = VPLPNEW_W0(MPL)*W0SD7
          VPLP_W1(MPL) = VPLPNEW_W1(MPL)*W1SD7
        end do
        call Ar_Bl_BL_EXT_AR_NEW(LIN,INTPOS,ISMA,1)
        ! SD1(8-8)    Ar(23)-Bl(31)-BL(13)-
        IWDL = JUST(LRI,LRK)
        IWDR = JUD(LRJ)
        do MPL=1,MHLP
          IWAL = LPNEW_LWEI(MPL)
          IWAR = LPNEW_RWEI(MPL)
          LP_LWEI(MPL) = IWALK_AD(JPADL,IPAEL,IWAL,IWDL)
          LP_RWEI(MPL) = IWALK_AD(JPAD,IPAE,IWAR,IWDR)
        end do
        do MPL=1,MTYPE
          VPLP_W0(MPL) = VPLPNEW_W0(MPL)*W0SD8
          VPLP_W1(MPL) = VPLPNEW_W1(MPL)*W1SD8
        end do
        call Ar_Bl_BL_EXT_AR_NEW(LIN,INTPOS,ISMA,1)
      end if
    end do
  end do
end do

end subroutine SDD_ABB_ACT_C_SGT0
