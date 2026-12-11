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

!=======================================================
! END OF DV, NEXT VD
!=======================================================

subroutine SS_DRL_ACT_BR_SGT0(LIN,LRA)
! SS(1-16) (11)-Drl(22)-
! SS(1-19) Drl(12)-C"(21)-
! SS(1-20) Drl(33)-C"(11)-C"(22)-
! SS(1-20) (11)Drl(33)-C"(22)-
! SS(1-20) (11)(22)Drl(33)-

use gugaci_global, only: ipae, ipael, jml, jmr, jpad, jpadl, just, lp_lwei, lp_rwei, lpnew_lwei, lpnew_rwei, lsm_inn, mhlp, mtype, &
                         norb_dz, norb_frz, vplp_w0, vplp_w1, vplpnew_w0, vplpnew_w1, w0_ss, w1_ss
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
    if (LMIJ /= JML) cycle
    ! SS(1-16) (11)-Drl(22)-
    IWDL = JUST(LRJ,LRI)
    IWDR = IWDL
    do MPL=1,MHLP
      IWAL = LPNEW_LWEI(MPL)
      IWAR = LPNEW_RWEI(MPL)
      LP_LWEI(MPL) = IWALK_AD(JPADL,IpaeL,IWAL,IWDL)
      LP_RWEI(MPL) = IWALK_AD(JPAD,Ipae,IWAR,IWDR)
    end do
    do MPL=1,MTYPE
      VPLP_W0(MPL) = VPLPNEW_W0(MPL)*W0_SS(16)
      VPLP_W1(MPL) = VPLPNEW_W1(MPL)*W1_SS(16)
    end do
    call Drl_BR_EXT_AL_NEW(LIN,LRJ,LRA)
    ! SS(1-18) Drl(11)-C"(22)-
    do MPL=1,MTYPE
      VPLP_W0(MPL) = VPLPNEW_W0(MPL)*W0_SS(18)
      VPLP_W1(MPL) = VPLPNEW_W1(MPL)*W1_SS(18)
    end do
    call Drl_BR_EXT_AL_NEW(LIN,LRI,LRA)
    ! SS(1-20) Drl(33)-C"(11)-C"(22)-
    ! SS(1-20) (11)Drl(33)-C"(22)-
    ! SS(1-20) (11)(22)Drl(33)-
    do MPL=1,MTYPE
      VPLP_W0(MPL) = VPLPNEW_W0(MPL)*W0_SS(20)
      VPLP_W1(MPL) = VPLPNEW_W1(MPL)*W1_SS(20)
    end do
    if (LRA > NORB_DZ) then
      call Drl_BR_SUM_AL_new(LIN,LRI,LRJ,LRA)
    else
      do LRK=1,norb_dz
        if (LRK == LRI) cycle
        if (LRK == LRJ) cycle
        call Drl_BR_EXT_AL_NEW(LIN,LRK,LRA)
      end do
    end if
  end do
end do

end subroutine SS_DRL_ACT_BR_SGT0
