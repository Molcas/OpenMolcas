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

subroutine dd_head_dbl_tail_act(lra)

use gugaci_global, only: jml, jmr, jpel, jper, jud, jwl, jwr, line, lrs, lsm_inn, norb_dz, norb_frz, w0, w0_dd, w1, w1_dd
use Constants, only: Zero
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: lra
integer(kind=iwp) :: imil, imir, iwdl, iwdr, lril, lrir, lrk, ni
real(kind=wp) :: vlop0, vlop1, w0dd1, w1dd1, wl, wltmp

! dd(19-1) ar(23)-bl(32)-
! dd(19-2) drl(22)-
! dd(19-3) drl(33)-
! dd(19-3) drl(33)-c"(22)-
do lril=norb_frz+1,norb_dz
  imil = lsm_inn(lril)
  if (imil /= jml) cycle
  iwdl = jud(lril)
  do lrir=lril,norb_dz
    imir = lsm_inn(lrir)
    if (imir /= jmr) cycle
    iwdr = jud(lrir)

    w0dd1 = w0_dd(1)
    w1dd1 = w1_dd(1)
    ni = mod(lrir-lril,2)
    if (ni == 0) then
      w0dd1 = -w0dd1
      w1dd1 = -w1dd1
    end if

    if ((lril == lrir) .and. (jwl < jwr)) then
      ! dd(19-2) drl(22)-
      vlop0 = w0*w0_dd(2)
      vlop1 = w1*w1_dd(2)
      !lril,lra
      if (line == 26) call comp_loop(9,lril,0,0,lra,vlop0,vlop1,wl)
      !lril,lrs,lra
      if (line == 28) call comp_loop(12,lril,0,lrs,lra,vlop0,vlop1,wl)
      !lril,lrs,lra
      if (line == 29) call comp_loop(11,lril,0,lrs,lra,vlop0,vlop1,wl)
      !wl = (vlop0-vlop1)*voint(lra,lril)
      !call prodab(3,jpel,iwdl,iwdr,jwl,jwr,wl,jper)
      ! dd(19-3) drl(33)-
      vlop0 = w0*w0_dd(3)
      vlop1 = Zero
      do lrk=1,norb_dz
        if (lrk == lril) cycle
        !list = list3(lrs,lra,lrk)
        !lrk,lra
        if (line == 26) call comp_loop(9,lrk,0,0,lra,vlop0,vlop1,wltmp)     !wyb
        !lrk,lrs,lra
        if (line == 28) call comp_loop(12,lrk,0,lrs,lra,vlop0,vlop1,wltmp)  !wyb
        !lrk,lrs,lra
        if (line == 29) call comp_loop(11,lrk,0,lrs,lra,vlop0,vlop1,wltmp)  !wyb
        !wl = wl+vlop0*voint(lrk,lra)
        wl = wltmp+wl
      end do
      call prodab(3,jpel,iwdl,iwdr,jwl,jwr,wl,jper)
    end if
    if (lril /= lrir) then
      ! dd(19-1) ar(23)-bl(32)-
      vlop0 = w0*w0dd1
      vlop1 = w1*w1dd1
      !lril,lrir,lra
      if (line == 26) call comp_loop(5,lril,lrir,lrs,lra,vlop0,vlop1,wl)
      !lril,lrir,lrs,lra
      if (line == 28) call comp_loop(7,lril,lrir,lrs,lra,vlop0,vlop1,wl)
      !lril,lrir,lrs,lra
      if (line == 29) call comp_loop(6,lril,lrir,lrs,lra,vlop0,vlop1,wl)
      !list = list4(lril,lrir,lrs,lra)
      !wl = vlop0*(vint_ci(list)-2*vint_ci(list+1))-vlop1*vint_ci(list) !1.1       !!!!!
      call prodab(3,jpel,iwdl,iwdr,jwl,jwr,wl,jper)
    end if
  end do
end do

end subroutine dd_head_dbl_tail_act
