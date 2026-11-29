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

subroutine D1V_Drl_BL_ACT_C_SGT0(LIN)
! D1V(24-1)  Ar(13)-
! D1V(24-2)  Drl(33)-BL(13)-

use gugaci_global, only: iml, imr, ipae, ipael, jml, jmr, jpad, jpadl, jud, lp_lwei, lp_rwei, lpnew_lwei, lpnew_rwei, lsm_inn, &
                         mhlp, mtype, norb_dz, norb_frz, vplp_w0, vplp_w1, vplpnew_w0, vplpnew_w1, w0_d1v
use Symmetry_Info, only: Mul
use Constants, only: Zero
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: lin
integer(kind=iwp) :: isma, iwal, iwar, iwdl, iwdr, lmi, lri, lrj, mpl, ni
real(kind=wp) :: w0
integer(kind=iwp), external :: iwalk_ad

ISMA = Mul(IML,IMR)
if (JMR /= 1) return
do LRI=NORB_FRZ+1,NORB_DZ
  LMI = LSM_INN(LRI)
  if (JML /= LMI) cycle
  NI = mod(NORB_DZ-LRI,2)
  ! D1V(24-1)  Ar(13)-
  W0 = W0_D1V(1)
  if (NI == 1) W0 = -W0_D1V(1)
  IWDL = JUD(LRI)
  IWDR = 0
  do MPL=1,MTYPE
    VPLP_W0(MPL) = VPLPNEW_W0(MPL)*W0
    VPLP_W1(MPL) = VPLPNEW_W1(MPL)*W0
  end do
  do MPL=1,MHLP
    IWAL = LPNEW_LWEI(MPL)
    IWAR = LPNEW_RWEI(MPL)
    LP_LWEI(MPL) = IWALK_AD(JPADL,IpaeL,IWAL,IWDL)
    LP_RWEI(MPL) = IWALK_AD(JPAD,Ipae,IWAR,IWDR)
  end do
  call Ar_DV_EXT_AR(51,isma,LRI,0)   !ar_dv
  ! D1V(24-2)  Drl(33)-BL(13)-
  W0 = W0_D1V(2)
  if (NI == 1) W0 = -W0_D1V(2)
  do MPL=1,MTYPE
    VPLP_W0(MPL) = VPLPNEW_W0(MPL)*W0
    VPLP_W1(MPL) = Zero
  end do
  do LRJ=1,LRI-1
    call Drl_BL_EXT_AR_NEW(LIN,LRJ,LRI)
  end do
end do

end subroutine D1V_Drl_BL_ACT_C_SGT0
