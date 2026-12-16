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

subroutine ttdd_head_dbl_tail_act(lra,lpcoe)

use gugaci_global, only: jml, jmr, jpel, jper, jud, just, jwl, jwr, lsm_inn, norb_dz, norb_frz, norb_inn, vint_ci, voint, w0, &
                         w0_t1d1, w1, w1_t1d1
use Symmetry_Info, only: Mul
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: lra, lpcoe(norb_dz+1:norb_inn)
integer(kind=iwp) :: iwdl, iwdr, jmlr, kcoe, list, lmd, lmi, lmij, lmj, lr, lrd, lri, lrj, lrk, ni, nocc
real(kind=wp) :: tcoe, vlop0, vlop1, w0td1, w0td2, w0td3, w0td4, w0td5, w1td2, w1td3, wl
integer(kind=iwp), external :: list3, list4

jmlr = Mul(jml,jmr)
! t1d1(15-1) (11)a&(13)
! t1d1(15-1) a&(13)c'(11)
! t1d1(15-5) (11)d&&l(33)b^l(13)
do lri=norb_frz+1,norb_dz
  lmi = lsm_inn(lri)
  if (lmi /= jmlr) cycle
  w0td1 = w0_t1d1(1)
  w0td4 = w0_t1d1(4)
  w0td5 = w0_t1d1(5)
  ni = mod(norb_dz-lri,2)
  if (ni == 1) then
    w0td1 = -w0td1
    w0td4 = -w0td4
    w0td5 = -w0td5
  end if
  ! t1d1(15-2) a&(13)c'(11)
  do lrd=lri+1,norb_dz
    lmd = lsm_inn(lrd)
    if (lmd /= jmr) cycle
    iwdl = just(lri,lrd)
    iwdr = jud(lrd)
    vlop0 = -w0*w0td1
    list = list3(lri,lra,lri)
    wl = voint(lri,lra)+vint_ci(list)           !310,act_coe,610,7
    list = list3(lri,lra,lrd)
    wl = wl+vint_ci(list+1)
    do lr=lri+1,norb_dz
      if (lr == lrd) cycle
      list = list3(lri,lra,lr)
      wl = wl+2*vint_ci(list+1)-vint_ci(list)       !310:neoc=2,coe=
    end do
    do lrk=norb_dz+1,lra
      list = list3(lri,lra,lrk)
      kcoe = lpcoe(lrk)
      call neoc(kcoe,nocc,tcoe)
      wl = wl+nocc*(vint_ci(list+1)+tcoe*vint_ci(list))
    end do
    wl = wl*vlop0
    ! t1d1(15-5) d&rl(33)b^l(13)c'(11)
    vlop0 = -w0*w0td5
    do lrk=1,lri-1
      list = list3(lri,lra,lrk)
      wl = wl-vlop0*(2*vint_ci(list+1)-vint_ci(list))
    end do
    call prodab(3,jpel,iwdl,iwdr,jwl,jwr,wl,jper)
  end do
  !---------------------------------------------------------------------
  do lrd=norb_frz+1,lri-1
    lmd = lsm_inn(lrd)
    if (lmd /= jmr) cycle
    iwdl = just(lrd,lri)
    iwdr = jud(lrd)
    ! t1d1(15-1) (11)a&(13)
    vlop0 = w0*w0td1
    list = list3(lri,lra,lri)
    wl = vlop0*(voint(lri,lra)+vint_ci(list))             !310,act_c
    do lr=lri+1,norb_dz
      list = list3(lri,lra,lr)
      wl = wl+vlop0*(2*vint_ci(list+1)-vint_ci(list))     !310:neoc=2,
    end do
    do lrk=norb_dz+1,lra
      list = list3(lri,lra,lrk)
      kcoe = lpcoe(lrk)
      call neoc(kcoe,nocc,tcoe)
      wl = wl+vlop0*nocc*(vint_ci(list+1)+tcoe*vint_ci(list))
    end do
    !wl = wl*vlop0
    ! t1d1(15-4) d&r&l(11)b^l(13)
    vlop0 = w0*w0td4
    vlop1 = w1*w0td4
    list = list3(lri,lra,lrd)
    wl = wl+(vlop0-vlop1)*vint_ci(list)-2*vlop0*vint_ci(list+1)
    ! t1d1(15-5) d&rl(33)c"(11)b^l(13)
    vlop0 = w0*w0td5
    do lrk=1,lri-1
      if (lrk == lrd) cycle
      list = list3(lri,lra,lrk)
      wl = wl+vlop0*(vint_ci(list)-2*vint_ci(list+1))      !4.3
    end do
    call prodab(3,jpel,iwdl,iwdr,jwl,jwr,wl,jper)
  end do
end do
do lri=norb_frz+1,norb_dz-1
  lmi = lsm_inn(lri)
  do lrj=lri+1,norb_dz
    lmj = lsm_inn(lrj)
    lmij = Mul(lmi,lmj)
    if (lmij /= jml) cycle
    iwdl = just(lri,lrj)

    ! t1d1(15-2) a&(13)b&r(13)b^r(31)
    do lrd=lrj+1,norb_dz
      lmd = lsm_inn(lrd)
      if (lmd /= jmr) cycle
      w0td2 = w0_t1d1(2)
      w1td2 = w1_t1d1(2)
      ni = mod(lrj-lri+norb_dz-lrd,2)
      if (ni == 0) w0td2 = -w0td2
      if (ni == 0) w1td2 = -w1td2

      iwdr = jud(lrd)
      vlop0 = w0*w0td2
      vlop1 = w1*w1td2
      list = list4(lri,lrj,lrd,lra)
      wl = vlop0*(vint_ci(list+2)+vint_ci(list))-vlop1*(vint_ci(list+2)-vint_ci(list))   !1.3
      call prodab(3,jpel,iwdl,iwdr,jwl,jwr,wl,jper)
    end do
    ! t1d1(15-3) a&(13)b&l(31)b^l(13)
    do lrd=lri+1,lrj-1
      lmd = lsm_inn(lrd)
      if (lmd /= jmr) cycle
      iwdr = jud(lrd)
      w0td3 = w0_t1d1(3)
      w1td3 = w1_t1d1(3)
      ni = mod(lrd-lri+norb_dz-lrj,2)
      if (ni == 0) w0td3 = -w0td3
      if (ni == 0) w1td3 = -w1td3
      vlop0 = w0*w0td3                !d6-8
      vlop1 = w1*w1td3
      list = list4(lri,lrd,lrj,lra)
      wl = vlop0*(vint_ci(list+2)-2*vint_ci(list+1))-vlop1*vint_ci(list+2)   !1.2
      call prodab(3,jpel,iwdl,iwdr,jwl,jwr,wl,jper)
    end do
  end do
end do

end subroutine ttdd_head_dbl_tail_act
