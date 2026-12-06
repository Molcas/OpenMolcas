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

subroutine TS2_EXT(LRI,LRJ,NK,IGF)

use gugaci_global, only: ipae, ipael, jml, jmr, jpad, jpadl, just, lp_lwei, lp_rwei, lpnew_lwei, lpnew_rwei, lsm_inn, max_innorb, &
                         mhlp, mtype, norb_frz, vplp_w0, vplp_w1, vplpnew_w1, w1_ts
use Symmetry_Info, only: Mul
use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Zero
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: lri, lrj, igf
integer(kind=iwp), intent(out) :: nk
integer(kind=iwp) :: iwal, iwar, k, lmi, lmj, lmk, lmki, lmkj, lrk, mpl, ni, npl
real(kind=wp) :: w1ts2
integer(kind=iwp), allocatable :: iwdl(:), iwdr(:)
integer(kind=iwp), external :: iwalk_ad

NK = 0
LMI = LSM_INN(LRI)
LMJ = LSM_INN(LRJ)
call mma_allocate(iwdl,max_innorb,label='iwdl')
call mma_allocate(iwdr,max_innorb,label='iwdr')
if (IGF == -1) then
  ! TS(3-2) Ar(23)-C'(22)-Bl(31)-   ACT -C"-
  do LRK=LRI+1,LRJ-1
    LMK = LSM_INN(LRK)
    LMKI = Mul(LMK,LMI)
    LMKJ = Mul(LMK,LMJ)
    if ((LMKI /= JML) .or. (LMKJ /= JMR)) cycle
    NK = NK+1
    IWDL(NK) = JUST(LRI,LRK)
    IWDR(NK) = JUST(LRK,LRJ)
  end do
  W1TS2 = -W1_TS(2)
else
  ! TS(3-2) (22)Ar(23)-Bl(31)-
  do LRK=NORB_FRZ+1,LRI-1
    LMK = LSM_INN(LRK)
    LMKI = Mul(LMK,LMI)
    LMKJ = Mul(LMK,LMJ)
    if ((LMKI /= JML) .or. (LMKJ /= JMR)) cycle
    NK = NK+1
    IWDL(NK) = JUST(LRK,LRI)
    IWDR(NK) = JUST(LRK,LRJ)
  end do
  W1TS2 = W1_TS(2)
end if
if (NK /= 0) then
  NI = mod(LRJ-LRI,2)
  if (NI == 0) W1TS2 = -W1TS2
  do MPL=1,MTYPE
    VPLP_W0(MPL) = Zero
    VPLP_W1(MPL) = VPLPNEW_W1(MPL)*W1TS2
  end do
  NPL = 0
  do MPL=1,MHLP
    IWAL = LPNEW_LWEI(MPL)
    IWAR = LPNEW_RWEI(MPL)
    do K=1,NK
      NPL = NPL+1
      LP_LWEI(NPL) = IWALK_AD(JPADL,IpaeL,IWAL,IWDL(K))
      LP_RWEI(NPL) = IWALK_AD(JPAD,Ipae,IWAR,IWDR(K))
    end do
  end do
end if
call mma_deallocate(iwdl)
call mma_deallocate(iwdr)

end subroutine TS2_EXT
