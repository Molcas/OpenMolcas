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

subroutine tttt_head_dbl_tail_act(lra)

use gugaci_global, only: jml, jmr, jpad, jpadl, jpel, jper, just, jwl, jwr, line, lrs, lsm_inn, norb_dz, norb_frz, w0, w0_t1t1, &
                         w1, w1_t1t1
use Symmetry_Info, only: Mul
use Constants, only: Zero
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: lra
integer(kind=iwp) :: iwdl, iwdr, lmi, lmij, lmj, lmm, lri, lrj, lrk, lrm, ni
real(kind=wp) :: vlop0, vlop1, w0tt1, w1tt1, wl, wltmp

! t1t1(12-1)  ar(13)-bl(31)-
! t1t1(12-1)  ar(13)-c'(11)-bl(31)-
! t1t1(12-1)  ar(13)-bl(31)-c"(11)-
do lri=norb_frz+1,norb_dz-1
  lmi = lsm_inn(lri)
  do lrj=lri+1,norb_dz
    lmj = lsm_inn(lrj)
    w0tt1 = w0_t1t1(1)
    w1tt1 = w1_t1t1(1)
    ni = mod(lrj-lri,2)
    if (ni == 0) then
      w0tt1 = -w0tt1
      w1tt1 = -w1tt1
    end if
    !list = list4(lri,lrj,lra,lrb)
    vlop0 = w0*w0tt1
    vlop1 = w1*w1tt1
    !lri,lrj,lra
    if (line == 26) call comp_loop(5,lri,lrj,lrs,lra,vlop0,vlop1,wl)
    !lri,lrj,lrs,lra
    if (line == 28) call comp_loop(7,lri,lrj,lrs,lra,vlop0,vlop1,wl)
    !lri,lrj,lrs,lra
    if (line == 29) call comp_loop(6,lri,lrj,lrs,lra,vlop0,vlop1,wl)
    !wl = (vlop0-vlop1)*vint_ci(list)-2*vlop0*vint_ci(list+1)
    ! t1t1(12-1)  (11)ar(13)-bl(31)-
    do lrm=norb_frz+1,lri-1
      lmm = lsm_inn(lrm)
      if ((jml /= Mul(lmi,lmm)) .or. (jmr /= Mul(lmm,lmj))) cycle
      iwdl = just(lrm,lri)
      iwdr = just(lrm,lrj)
      call prodab(3,jpel,iwdl,iwdr,jwl,jwr,wl,jper)
    end do
    ! t1t1(12-1)  ar(13)-bl(31)-c"(11)-
    do lrm=lrj+1,norb_dz
      lmm = lsm_inn(lrm)
      if ((jml /= Mul(lmi,lmm)) .or. (jmr /= Mul(lmm,lmj))) cycle
      iwdl = just(lri,lrm)
      iwdr = just(lrj,lrm)
      call prodab(3,jpel,iwdl,iwdr,jwl,jwr,wl,jper)
    end do
    ! t1t1(12-1)  ar(13)-c'(11)-bl(31)-
    do lrm=lri+1,lrj-1
      lmm = lsm_inn(lrm)
      if ((jml /= Mul(lmi,lmm)) .or. (jmr /= Mul(lmm,lmj))) cycle
      iwdl = just(lri,lrm)
      iwdr = just(lrm,lrj)
      call prodab(3,jpel,iwdl,iwdr,jwl,jwr,-wl,jper)
    end do
  end do
end do

if (jpad /= jpadl) return
if (jwl >= jwr) return

do lri=norb_frz+1,norb_dz
  lmi = lsm_inn(lri)
  do lrj=lri+1,norb_dz               !bbs_tmp
    lmj = lsm_inn(lrj)
    lmij = Mul(lmi,lmj)
    if (jml /= lmij) cycle
    vlop0 = w0*w0_t1t1(2)
    vlop1 = w1*w1_t1t1(2)
    ! t1t1(12-2)  (11)drl(11)-
    !lri,lra
    if (line == 26) call comp_loop(9,lri,0,0,lra,vlop0,vlop1,wl)
    !lrk,lrs,lra
    if (line == 28) call comp_loop(12,lri,0,lrs,lra,vlop0,vlop1,wl)
    !lrk,lrs,lra
    if (line == 29) call comp_loop(11,lri,0,lrs,lra,vlop0,vlop1,wl)
    ! t1t1(12-2)  drl(11)-c"(11)-
    !lrj,lra
    if (line == 26) call comp_loop(9,lrj,0,0,lra,vlop0,vlop1,wltmp)
    !lrj,lrs,lra
    if (line == 28) call comp_loop(12,lrj,0,lrs,lra,vlop0,vlop1,wltmp)
    !lrj,lrs,lra
    if (line == 29) call comp_loop(11,lrj,0,lrs,lra,vlop0,vlop1,wltmp)
    wl = wl+wltmp
    ! t1t1(12-3)  (11)(11)drl(33)-
    ! t1t1(12-3)  (11)drl(33)-c"(11)-
    ! t1t1(12-3)  drl(33)-c"(11)-c"(11)-
    do lrk=1,norb_dz
      if (lrk == lri) cycle
      if (lrk == lrj) cycle
      vlop0 = w0*w0_t1t1(3)
      vlop1 = Zero
      !lrk,lra
      if (line == 26) call comp_loop(9,lrk,0,0,lra,vlop0,vlop1,wltmp)
      !lrk,lrs,lra
      if (line == 28) call comp_loop(12,lrk,0,lrs,lra,vlop0,vlop1,wltmp)
      !lrk,lrs,lra
      if (line == 29) call comp_loop(11,lrk,0,lrs,lra,vlop0,vlop1,wltmp)
      wl = wl+wltmp
    end do
    iwdl = just(lri,lrj)
    iwdr = iwdl
    call prodab(3,jpel,iwdl,iwdr,jwl,jwr,wl,jper)
  end do
end do

end subroutine tttt_head_dbl_tail_act
