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

subroutine D1V_Ar_ACT_BlBL_SGT0(LIN,LRA)
! D1V(24-1)  Ar(13)-

use gugaci_global, only: iml, imr, intind_ijka, ipae, ipael, jml, jmr, jpad, jpadl, jud, lp_lwei, lp_rwei, lpnew_lwei, lpnew_rwei, &
                         lsm_inn, mhlp, mtype, norb_dz, norb_frz, vplp_w0, vplp_w1, vplpnew_w0, vplpnew_w1, w0_d1v, w1_d1v
use Symmetry_Info, only: Mul
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: lin, lra
integer(kind=iwp) :: ijk, intpos, isma, iwal, iwar, iwdl, iwdr, lmi, lri, mpl
real(kind=wp) :: w0dv1, w1dv1
integer(kind=iwp), external :: iwalk_ad

ISMA = Mul(IML,IMR)
do LRI=NORB_FRZ+1,NORB_DZ
  LMI = LSM_INN(LRI)
  if ((JML /= LMI) .or. (JMR /= 1)) cycle
  W0DV1 = W0_D1V(1)
  W1DV1 = W1_D1V(1)
  if (mod(NORB_DZ-LRI,2) == 1) then
    W0DV1 = -W0_D1V(1)
    W1DV1 = -W1_D1V(1)
  end if
  IJK = LRI-NORB_FRZ+LRA
  INTPOS = INTIND_IJKA(IJK)
  IWDL = JUD(LRI)
  IWDR = 0
  do MPL=1,MHLP
    IWAL = LPNEW_LWEI(MPL)
    IWAR = LPNEW_RWEI(MPL)
    LP_LWEI(MPL) = IWALK_AD(JPADL,IPAEL,IWAL,IWDL)
    LP_RWEI(MPL) = IWALK_AD(JPAD,IPAE,IWAR,IWDR)
  end do
  do MPL=1,MTYPE
    VPLP_W0(MPL) = VPLPNEW_W0(MPL)*W0DV1
    VPLP_W1(MPL) = VPLPNEW_W1(MPL)*W1DV1
  end do
  call Ar_Bl_BL_EXT_AR_NEW(LIN,INTPOS,ISMA,1)
end do

end subroutine D1V_Ar_ACT_BlBL_SGT0
