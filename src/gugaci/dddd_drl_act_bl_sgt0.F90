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

subroutine DDDD_Drl_ACT_BL_SGT0(LIN,LRA)
! D1D1(20-2) Drl(11)-
! D1D1(20-3) (11)Drl(33)-
! D1D1(20-3) Drl(33)-C"(11)-

use gugaci_global, only: ipae, ipael, jml, jmr, jpad, jpadl, jud, lp_lwei, lp_rwei, lpnew_lwei, lpnew_rwei, lsm_inn, mhlp, mtype, &
                         norb_dz, norb_frz, vplp_w0, vplp_w1, vplpnew_w0, vplpnew_w1, w0_d1d1, w1_d1d1
use Definitions, only: iwp

implicit none
integer(kind=iwp), intent(in) :: lin, lra
integer(kind=iwp) :: iwal, iwar, iwdl, iwdr, lmi, lri, lrj, mpl
integer(kind=iwp), external :: iwalk_ad

if (JML /= JMR) return
do LRI=NORB_FRZ+1,NORB_DZ
  LMI = LSM_INN(LRI)
  if (JML /= LMI) cycle
  ! D1D1(20-2) Drl(11)-
  IWDL = JUD(LRI)
  IWDR = IWDL
  do MPL=1,MHLP
    IWAL = LPNEW_LWEI(MPL)
    IWAR = LPNEW_RWEI(MPL)
    LP_LWEI(MPL) = IWALK_AD(JPADL,IPAEL,IWAL,IWDL)
    LP_RWEI(MPL) = IWALK_AD(JPAD,IPAE,IWAR,IWDR)
  end do
  do MPL=1,MTYPE
    VPLP_W0(MPL) = VPLPNEW_W0(MPL)*W0_D1D1(2)
    VPLP_W1(MPL) = VPLPNEW_W1(MPL)*W1_D1D1(2)
  end do
  call Drl_BL_EXT_AR_NEW(LIN,LRI,LRA)
  do MPL=1,MTYPE
    VPLP_W0(MPL) = VPLPNEW_W0(MPL)*W0_D1D1(3)
    VPLP_W1(MPL) = VPLPNEW_W1(MPL)*W1_D1D1(3)
  end do
  do LRJ=1,NORB_DZ
    if (LRJ == LRI) cycle
    ! D1D1(20-3) Drl(33)-C"(11)-
    ! D1D1(20-3) (11)Drl(33)-
    call Drl_BL_EXT_AR_NEW(LIN,LRJ,LRA)
  end do
end do

end subroutine DDDD_Drl_ACT_BL_SGT0
