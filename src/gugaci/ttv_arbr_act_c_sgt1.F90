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

subroutine TTV_ArBr_ACT_C_SGT1(LIN,LRA)
! T1V(18) Ar(13)-Br(13)-

use gugaci_global, only: iml, imr, intind_ijka, ipae, ipael, jml, jmr, jpad, jpadl, just, lp_lwei, lp_rwei, lpnew_lwei, &
                         lpnew_rwei, lsm_inn, mhlp, mtype, ngw2, ngw3, norb_dz, norb_frz, vplp_w0, vplp_w1, vplpnew_w1, w1_t1v
use Symmetry_Info, only: Mul
use Constants, only: Zero
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: lin, lra
integer(kind=iwp) :: ijk, intpos, isma, iwal, iwar, iwdl, iwdr, lmi, lmij, lmj, lri, lrj, mpl
real(kind=wp) :: w1tv1
integer(kind=iwp), external :: iwalk_ad

isma = Mul(iml,imr)
do LRI=NORB_FRZ+1,NORB_DZ
  LMI = LSM_INN(LRI)
  do LRJ=LRI+1,NORB_DZ
    LMJ = LSM_INN(LRJ)
    LMIJ = Mul(LMI,LMJ)
    if ((JML /= LMIJ) .or. (JMR /= 1)) cycle
    W1TV1 = W1_T1V
    if (mod(LRJ-LRI,2) == 0) W1TV1 = -W1TV1
    IJK = LRI-NORB_FRZ+NGW2(LRJ-NORB_FRZ)+NGW3(LRA-NORB_FRZ)
    INTPOS = INTIND_IJKA(IJK)
    IWDL = JUST(LRI,LRJ)
    IWDR = 0
    do MPL=1,MHLP
      IWAL = LPNEW_LWEI(MPL)
      IWAR = LPNEW_RWEI(MPL)
      LP_LWEI(MPL) = IWALK_AD(JPADL,IPAEL,IWAL,IWDL)
      LP_RWEI(MPL) = IWALK_AD(JPAD,IPAE,IWAR,IWDR)
    end do
    do MPL=1,MTYPE
      VPLP_W0(MPL) = Zero
      VPLP_W1(MPL) = VPLPNEW_W1(MPL)*W1TV1
    end do
    call Ar_Br_BR_EXT_AR_NEW(LIN,INTPOS,ISMA)
  end do
end do

end subroutine TTV_ArBr_ACT_C_SGT1
