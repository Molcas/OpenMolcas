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

subroutine d1d_head_dbl_tail_act(lra)

use gugaci_global, only: jml, jmr, jpel, jper, jud, jwl, jwr, line, lrs, lsm_inn, norb_dz, norb_frz, w1, w1_d1d
use Constants, only: Zero
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: lra
integer(kind=iwp) :: iwdl, iwdr, lmi, lmj, lri, lrj
real(kind=wp) :: vlop0, vlop1, wl

! d1d(22-1)   ar(13)-bl(32)-
! d1d(22-2)   drl(12)-
do lri=norb_frz+1,norb_dz-1
  lmi = lsm_inn(lri)
  iwdl = jud(lri)
  do lrj=lri+1,norb_dz
    lmj = lsm_inn(lrj)
    if ((jml /= lmi) .or. (jmr /= lmj)) cycle
    vlop1 = w1*w1_d1d(1)
    vlop0 = Zero
    if (mod(lrj-lri,2) == 0) vlop1 = -vlop1
    !lri,lrj,lra
    if (line == 26) call comp_loop(5,lri,lrj,lrs,lra,vlop0,vlop1,wl)
    !lril,lrj,lrs,lra
    if (line == 28) call comp_loop(7,lri,lrj,lrs,lra,vlop0,vlop1,wl)
    !lri,lrj,lrs,lra
    if (line == 29) call comp_loop(6,lri,lrj,lrs,lra,vlop0,vlop1,wl)
    !list = list3(lri,lrj,lra)
    !wl = -vlop1*vint_ci(list)
    iwdr = jud(lrj)
    call prodab(3,jpel,iwdl,iwdr,jwl,jwr,wl,jper)
  end do
end do
vlop1 = w1*w1_d1d(2)
vlop0 = Zero
do lri=norb_frz+1,norb_dz
  ! d1d(22-2)   drl(12)-
  lmi = lsm_inn(lri)
  if ((jml /= lmi) .or. (jmr /= lmi)) cycle
  !lri,lra
  if (line == 26) call comp_loop(9,lri,0,0,lra,vlop0,vlop1,wl)
  !lri,lrs,lra
  if (line == 28) call comp_loop(12,lri,0,lrs,lra,vlop0,vlop1,wl)
  !lri,lrs,lra
  if (line == 29) call comp_loop(11,lri,0,lrs,lra,vlop0,vlop1,wl)
  !vlop1 = w1*w1_d1d(2)
  !wl = -vlop1*voint(lri,lra)
  iwdl = jud(lri)
  iwdr = iwdl
  call prodab(3,jpel,iwdl,iwdr,jwl,jwr,wl,jper)
end do

end subroutine d1d_head_dbl_tail_act
