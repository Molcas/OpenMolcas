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

subroutine sv_head_dbl_tail_act(lra)

use gugaci_global, only: jb_sys, jml, jpel, jper, just, jwl, jwr, line, lrs, lsm_inn, norb_dz, norb_frz, w0, w0_sv, w1, w1_sv
use Symmetry_Info, only: Mul
use Constants, only: Zero
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: lra
integer(kind=iwp) :: iwdl, iwdr, lmi, lmij, lmj, lri, lrj, ni
real(kind=wp) :: vlop0, vlop1, w0sv1, w0sv2, w1sv1, w1sv2, wl

! sv(10-1) ar(13)-br(23)-
! sv(10-2) ar(23)-br(13)-
! sv(10-3) drr(03)-
iwdr = 0
do lri=norb_frz+1,norb_dz
  lmi = lsm_inn(lri)
  do lrj=lri,norb_dz
    lmj = lsm_inn(lrj)
    lmij = Mul(lmi,lmj)
    if (lmij /= jml) cycle
    w0sv1 = w0_sv(1)
    w1sv1 = w1_sv(1)
    w0sv2 = w0_sv(2)
    w1sv2 = w1_sv(2)
    ni = mod(lrj-lri,2)
    if (ni == 0) then
      w0sv1 = -w0sv1
      w1sv1 = -w1sv1
      w0sv2 = -w0sv2
      w1sv2 = -w1sv2
    end if
    iwdl = just(lri,lrj)
    if (lri == lrj) then
      vlop0 = w0*w0_sv(3)            !d10-3
      vlop1 = Zero
      !wl = vlop0*voint(lra,lri)/2
      !lri,lra
      ! wyb if (line == 25) call comp_loop(8,lri,lrg,lrs,lra,vlop0,vlop1,wl)
      if (line == 25) call comp_loop(8,lri,0,0,lra,vlop0,vlop1,wl)
      !lri,lrs,lra
      ! wyb if (line == 27) call comp_loop(10,lri,lrs,lra,lra,vlop0,vlop1,wl)
      if (line == 27) call comp_loop(10,lri,0,lrs,lra,vlop0,vlop1,wl)
      call prodab(3,jpel,iwdl,iwdr,jwl,jwr,wl,jper)
    else
      vlop0 = w0*w0sv2             !d10-2
      vlop1 = w1*w1sv2
      !list = list3(lri,lrj,lra)
      !wl = (vlop0+vlop1)*vint_ci(list)        !2.1          !!!!!
      !lri,lrj,lra
      if (line == 25) call comp_loop(3,lri,lrj,lrs,lra,vlop0,vlop1,wl)
      !lri,lrj,lrs,lra
      if (line == 27) call comp_loop(4,lri,lrj,lrs,lra,vlop0,vlop1,wl)
      call prodab(3,jpel,iwdl,iwdr,jwl,jwr,wl,jper)
      if (jb_sys > 0) then
        iwdl = just(lrj,lri)
        vlop0 = w0*w0sv1
        vlop1 = w1*w1sv1
        !list = list3(lri,lrj,lra)
        !wl = (vlop0+vlop1)*vint_ci(list)        !2.1          !!!!!
        !lri,lrj,lra
        if (line == 25) call comp_loop(3,lri,lrj,lrs,lra,vlop0,vlop1,wl)
        !lri,lrj,lrs,lra
        if (line == 27) call comp_loop(4,lri,lrj,lrs,lra,vlop0,vlop1,wl)
        call prodab(3,jpel,iwdl,iwdr,jwl,jwr,wl,jper)
      end if
    end if
  end do
end do

end subroutine sv_head_dbl_tail_act
