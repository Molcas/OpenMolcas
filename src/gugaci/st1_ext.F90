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

subroutine ST1_EXT(LRI,LRJ,NK)

use gugaci_global, only: ipae, ipael, jml, jmr, jpad, jpadl, just, lp_lwei, lp_rwei, lpnew_lwei, lpnew_rwei, lsm_inn, mhlp, mtype, &
                         vplp_w0, vplp_w1, vplpnew_w1, w1_st
use Symmetry_Info, only: Mul
use Constants, only: Zero
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: lri, lrj
integer(kind=iwp), intent(out) :: nk
integer(kind=iwp) :: iwal, iwar, iwdl, iwdr, lmi, lmij, lmj, mpl, ni
real(kind=wp) :: w1st1
integer(kind=iwp), external :: iwalk_ad

LMI = LSM_INN(LRI)
LMJ = LSM_INN(LRJ)
LMIJ = Mul(LMI,LMJ)
NK = 0
if ((JML /= 1) .or. (LMIJ /= JMR)) return
NK = 1
W1ST1 = W1_ST(1)
NI = mod(LRJ-LRI,2)
if (NI == 0) W1ST1 = -W1ST1
! ST(2-1) Ar(02)-Bl(32)-
IWDL = JUST(LRI,LRI)
IWDR = JUST(LRI,LRJ)
do MPL=1,MHLP
  IWAL = LPNEW_LWEI(MPL)
  IWAR = LPNEW_RWEI(MPL)
  LP_LWEI(MPL) = IWALK_AD(JPADL,IpaeL,IWAL,IWDL)
  LP_RWEI(MPL) = IWALK_AD(JPAD,Ipae,IWAR,IWDR)
end do
do MPL=1,MTYPE
  VPLP_W0(MPL) = Zero
  VPLP_W1(MPL) = VPLPNEW_W1(MPL)*W1ST1
end do

end subroutine ST1_EXT
