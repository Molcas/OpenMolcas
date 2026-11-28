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

subroutine SDD_DrrBR_ACT_C_SGT0(LIN)
! SD1(8-9)    Drr(03)-BR(31)-

use gugaci_global, only: ipae, ipael, jml, jmr, jpad, jpadl, jud, just, lp_lwei, lp_rwei, lpnew_lwei, lpnew_rwei, lsm_inn, mhlp, &
                         mtype, norb_dz, norb_frz, vplp_w0, vplp_w1, vplpnew_w0, w0_sd1
use Constants, only: Zero
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: lin
integer(kind=iwp) :: iwal, iwar, iwdl, iwdr, lmj, lri, lrj, mpl
real(kind=wp) :: w0sd
integer(kind=iwp), external :: iwalk_ad

do LRI=NORB_FRZ+1,NORB_DZ
  do LRJ=LRI+1,NORB_DZ
    LMJ = LSM_INN(LRJ)
    if ((JML /= 1) .or. (JMR /= LMJ)) cycle
    W0SD = W0_SD1(9)
    if (mod(NORB_DZ-LRJ,2) == 1) W0SD = -W0SD
    IWDL = JUST(LRI,LRI)
    IWDR = JUD(LRJ)
    do MPL=1,MHLP
      IWAL = LPNEW_LWEI(MPL)
      IWAR = LPNEW_RWEI(MPL)
      LP_LWEI(MPL) = IWALK_AD(JPADL,IpaeL,IWAL,IWDL)
      LP_RWEI(MPL) = IWALK_AD(JPAD,Ipae,IWAR,IWDR)
    end do
    do MPL=1,MTYPE
      VPLP_W0(MPL) = VPLPNEW_W0(MPL)*W0SD
      VPLP_W1(MPL) = Zero
    end do
    call Drr_BR_EXT_AR(LIN,LRI,LRJ)
  end do
end do

end subroutine SDD_DrrBR_ACT_C_SGT0
