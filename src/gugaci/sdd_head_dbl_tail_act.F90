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

subroutine sdd_head_dbl_tail_act(lra,lpcoe)

use gugaci_global, only: jb_sys, jml, jmr, jpel, jper, jud, just, jwl, jwr, lsm_inn, norb_dz, norb_frz, norb_inn, vint_ci, voint, &
                         w0, w0_sd1, w1, w1_sd1
use Symmetry_Info, only: Mul
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: lra, lpcoe(norb_dz+1:norb_inn)
integer(kind=iwp) :: iwdl, iwdl1, iwdr, jmlr, kcoe, list, lmd, lmi, lmij, lmj, lr, lrd, lri, lrj, lrk, ni, nocc
real(kind=wp) :: tcoe, vlop0, vlop1, w0sd1, w0sd10, w0sd11, w0sd12, w0sd13, w0sd2, w0sd3, w0sd4, w0sd5, w0sd6, w0sd7, w0sd8, &
                 w0sd9, w1sd10, w1sd2, w1sd3, w1sd4, w1sd5, w1sd6, w1sd7, w1sd8, wl
integer(kind=iwp), external :: list3, list4

jmlr = Mul(jml,jmr)
! sd1(8-1) a&r(01)-
! sd1(8-2) c(11)a&r(23)-
! sd1(8-3) a&r(13)c'(21)-
! sd1(8-4) a&r(23)c'(11)-
! sd1(8-5) a&r(13)b&r(23)b^r(31)
! sd1(8-6) a&r(23)b&r(13)b^r(31)
! sd1(8-7) a&r(13)b&l(31)b^l(23)
! sd1(8-8) a&r(23)b&l(31)b^l(13)
! sd1(8-9) d&r&r(03)b^r(31)
! sd1(8-10) d&r&l(11)b^l(23)
! sd1(8-11) d&r&l(33)b^l(01)
! sd1(8-12) d&r&l(33)b^l(23)
! sd1(8-13) d&r&l(33)c"(13)b^l(23)
! sd1(8-14) d&r&l(33)b^l(11)c'(23)
! sd1(8-15) d&r&l(33)b^l(23)c'(11)
if (jml == 1) then
  do lri=norb_frz+1,norb_dz
    ! sd1(8-1) a&r(01)-
    lmi = lsm_inn(lri)
    iwdl = just(lri,lri)
    w0sd1 = w0_sd1(1)
    w0sd11 = w0_sd1(9)
    ni = mod(norb_dz-lri,2)
    if (ni == 1) then
      w0sd1 = -w0sd1
      w0sd11 = -w0sd11
    end if
    if (lmi == jmlr) then
      iwdr = jud(lri)
      vlop0 = w0*w0sd1
      wl = vlop0*voint(lri,lra)             !310,act_coe,610,710
      do lr=lri+1,norb_dz
        list = list3(lri,lra,lr)
        wl = wl+vlop0*(2*vint_ci(list+1)-vint_ci(list)) !  310:neoc=2,
      end do
      do lrk=norb_dz+1,lra
        list = list3(lri,lra,lrk)
        kcoe = lpcoe(lrk)
        call neoc(kcoe,nocc,tcoe)
        wl = wl+vlop0*nocc*(vint_ci(list+1)+tcoe*vint_ci(list))
      end do
      !wl = wl*vlop0
      ! sd1(8-11) d&rl(33)b^l(01)
      vlop0 = w0*w0sd11
      do lrk=1,lri-1
        list = list3(lri,lra,lrk)
        wl = wl+vlop0*(vint_ci(list)-2*vint_ci(list+1))
      end do
      call prodab(3,jpel,iwdl,iwdr,jwl,jwr,wl,jper)
    end if
    ! sd1(8-9) d&r&r(03)b^r(31)
    do lrd=lri+1,norb_dz
      lmd = lsm_inn(lrd)
      if (lmd /= jmr) cycle
      w0sd9 = w0_sd1(9)
      ni = mod(norb_dz-lrd,2)
      if (ni == 1) w0sd9 = -w0sd9
      iwdr = jud(lrd)
      vlop0 = w0*w0sd9
      list = list3(lrd,lra,lri)
      wl = vint_ci(list)*vlop0
      call prodab(3,jpel,iwdl,iwdr,jwl,jwr,wl,jper)
    end do
  end do
end if

do lri=norb_frz+1,norb_dz
  lmi = lsm_inn(lri)
  do lrj=lri+1,norb_dz
    if (lri == lrj) cycle
    lmj = lsm_inn(lrj)
    lmij = Mul(lmi,lmj)
    if (lmij /= jml) cycle
    w0sd2 = w0_sd1(2)
    w1sd2 = w1_sd1(2)
    w0sd3 = w0_sd1(3)
    w1sd3 = w1_sd1(3)
    w0sd4 = w0_sd1(4)
    w1sd4 = w1_sd1(4)
    w0sd10 = w0_sd1(10)
    w1sd10 = w1_sd1(10)
    w0sd11 = w0_sd1(11)
    w0sd12 = w0_sd1(12)
    w0sd13 = w0_sd1(13)
    ni = mod(norb_dz-lrj,2)
    if (ni == 1) then
      w0sd2 = -w0sd2
      w1sd2 = -w1sd2
      w0sd10 = -w0sd10
      w1sd10 = -w1sd10
      w0sd11 = -w0sd11
    end if
    if (mod(norb_dz-lri,2) == 1) then
      w0sd3 = -w0sd3
      w1sd3 = -w1sd3
      w0sd4 = -w0sd4
      w1sd4 = -w1sd4
      w0sd12 = -w0sd12
      w0sd13 = -w0sd13
    end if
    iwdl = just(lrj,lri)
    iwdl1 = just(lri,lrj)
    !*******************************************************************
    ! sd1(8-2) c(11)-a&r(23)-
    if (lmi == jmr) then
      iwdl = just(lrj,lri)
      iwdr = jud(lri)
      vlop0 = w0*w0sd2
      list = list3(lrj,lra,lrj)
      wl = vlop0*(voint(lrj,lra)+vint_ci(list))          !310,act_co
      do lr=lrj+1,norb_dz
        list = list3(lrj,lra,lr)
        wl = wl+vlop0*(2*vint_ci(list+1)-vint_ci(list)) !  310:neoc=
      end do
      do lrk=norb_dz+1,lra
        list = list3(lrj,lra,lrk)
        kcoe = lpcoe(lrk)
        call neoc(kcoe,nocc,tcoe)
        wl = wl+vlop0*nocc*(vint_ci(list+1)+tcoe*vint_ci(list))
      end do
      !wl = wl*vlop0
      ! sd1(8-10) d&r&l(11)b^l(23)
      vlop0 = w0*w0sd10
      vlop1 = w1*w1sd10
      list = list3(lrj,lra,lri)
      wl = wl+(vlop0-vlop1)*vint_ci(list)-2*vlop0*vint_ci(list+1)
      ! sd1(8-11) (11)d&r&l(33)b^l(23)
      ! sd1(8-11) d&r&l(33)c"(11)b^l(23)
      vlop0 = w0*w0sd11
      do lrk=1,lrj-1
        if (lrk == lri) cycle
        list = list3(lrj,lra,lrk)
        wl = wl+vlop0*(vint_ci(list)-2*vint_ci(list+1))
      end do
      call prodab(3,jpel,iwdl,iwdr,jwl,jwr,wl,jper)
    end if

    ! sd1(8-3) a&r(13)-c'(21)-
    if (lmj == jmr) then
      vlop0 = -w0*w0sd3
      list = list3(lri,lra,lri)
      wl = voint(lri,lra)+vint_ci(list)             !310,act_coe,610
      list = list3(lri,lra,lrj)
      wl = wl+vint_ci(list+1)+jb_sys*vint_ci(list)         !310
      do lr=lri+1,norb_dz
        if (lr == lrj) cycle
        list = list3(lri,lra,lr)
        wl = wl+2*vint_ci(list+1)-vint_ci(list)       !310:neoc=2,co
      end do
      do lrk=norb_dz+1,lra
        list = list3(lri,lra,lrk)
        kcoe = lpcoe(lrk)
        call neoc(kcoe,nocc,tcoe)
        wl = wl+nocc*(vint_ci(list+1)+tcoe*vint_ci(list))
      end do
      wl = wl*vlop0
      ! sd1(8-12) drl(33)-bl(13)-c'(21)-
      iwdl = just(lrj,lri)
      iwdr = jud(lrj)
      vlop0 = -w0*w0sd12
      do lrk=1,lri-1
        list = list3(lri,lra,lrk)
        wl = wl-vlop0*(2*vint_ci(list+1)-vint_ci(list))
      end do
      call prodab(3,jpel,iwdl,iwdr,jwl,jwr,wl,jper)
    end if
    ! sd1(8-4) a&r(23)-c'(11)-
    if (lmj == jmr) then
      vlop0 = -w0*w0sd4
      list = list3(lri,lra,lri)
      wl = voint(lri,lra)+vint_ci(list)           !310,act_coe,610
      list = list3(lri,lra,lrj)
      wl = wl+vint_ci(list+1)-vint_ci(list)       !310 c(11)neoc=
      do lr=lri+1,norb_dz
        if (lr == lrj) cycle
        list = list3(lri,lra,lr)
        wl = wl+2*vint_ci(list+1)-vint_ci(list)   !310:neoc=2,co
      end do
      do lrk=norb_dz+1,lra
        list = list3(lri,lra,lrk)
        kcoe = lpcoe(lrk)
        call neoc(kcoe,nocc,tcoe)
        wl = wl+nocc*(vint_ci(list+1)+tcoe*vint_ci(list))
      end do
      wl = wl*vlop0
      ! sd1(8-13) drl(33)-bl(23)-c'(11)-
      iwdl = just(lri,lrj)
      iwdr = jud(lrj)
      vlop0 = -w0*w0sd13
      do lrk=1,lri-1
        list = list3(lri,lra,lrk)
        wl = wl-vlop0*(2*vint_ci(list+1)-vint_ci(list))
      end do
      call prodab(3,jpel,iwdl,iwdr,jwl,jwr,wl,jper)
    end if
    ! sd1(8-5) a&r(13)b&r(23)b^r(31)
    do lrd=lrj+1,norb_dz
      lmd = lsm_inn(lrd)
      if (lmd /= jmr) cycle
      iwdl = just(lrj,lri)
      iwdr = jud(lrd)
      w0sd5 = w0_sd1(5)
      w1sd5 = w1_sd1(5)
      ni = mod(lrj-lri+norb_dz-lrd,2)
      if (ni == 0) w0sd5 = -w0sd5
      if (ni == 0) w1sd5 = -w1sd5
      vlop0 = w0*w0sd5
      vlop1 = w1*w1sd5
      list = list4(lri,lrj,lrd,lra)
      wl = (vlop0-vlop1)*vint_ci(list+2)+(vlop0+vlop1)*vint_ci(list)     !1.3
      call prodab(3,jpel,iwdl,iwdr,jwl,jwr,wl,jper)
      ! sd1(8-6) a&r(23)b&r(13)b^r(31)
      iwdl = just(lri,lrj)
      w0sd6 = w0_sd1(6)
      w1sd6 = w1_sd1(6)
      ni = mod(lrj-lri+norb_dz-lrd,2)
      if (ni == 0) w0sd6 = -w0sd6
      if (ni == 0) w1sd6 = -w1sd6
      vlop0 = w0*w0sd6
      vlop1 = w1*w1sd6
      list = list4(lri,lrj,lrd,lra)
      wl = (vlop0-vlop1)*vint_ci(list+2)+(vlop0+vlop1)*vint_ci(list)     !1.3
      call prodab(3,jpel,iwdl1,iwdr,jwl,jwr,wl,jper)
    end do
    ! sd1(8-7) a&r(13)b&l(31)b^l(23)
    do lrd=lri+1,lrj-1
      lmd = lsm_inn(lrd)
      if (lmd /= jmr) cycle
      iwdr = jud(lrd)
      iwdl = just(lrj,lri)
      w0sd7 = w0_sd1(7)
      w1sd7 = w1_sd1(7)
      ni = mod(lrd-lri+norb_dz-lrj,2)
      if (ni == 0) w0sd7 = -w0sd7
      if (ni == 0) w1sd7 = -w1sd7
      vlop0 = w0*w0sd7
      vlop1 = w1*w1sd7
      list = list4(lri,lrd,lrj,lra)
      wl = (vlop0-vlop1)*vint_ci(list+2)-2*vlop0*vint_ci(list+1)         !1.2
      call prodab(3,jpel,iwdl,iwdr,jwl,jwr,wl,jper)
      ! sd1(8-8) a&r(23)b&l(31)b^l(13)
      iwdl = just(lri,lrj)
      w0sd8 = w0_sd1(8)
      w1sd8 = w1_sd1(8)
      ni = mod(lrd-lri+norb_dz-lrj,2)
      if (ni == 0) w0sd8 = -w0sd8
      if (ni == 0) w1sd8 = -w1sd8
      vlop0 = w0*w0sd8
      vlop1 = w1*w1sd8
      list = list4(lri,lrd,lrj,lra)
      wl = (vlop0-vlop1)*vint_ci(list+2)-2*vlop0*vint_ci(list+1)         !1.2
      call prodab(3,jpel,iwdl1,iwdr,jwl,jwr,wl,jper)
    end do
  end do
end do

end subroutine sdd_head_dbl_tail_act
