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

subroutine lp_head_in_act_1()      !for dv,td,sd

use gugaci_global, only: iml, imr, intind_ijka, linelp, log_prod, logic_br, lpblock, lsm_inn, mhlp, ngw2, ngw3, nlg1, nlg2, &
                         norb_dz, norb_frz, norb_inn
use Symmetry_Info, only: Mul
use Definitions, only: iwp

implicit none
integer(kind=iwp) :: ijk, imlr, intpos, lma, lmai, lmk, lra, lrai, lraj, lrak, lsmi, lsmij, lsmj, lsmk, mh

imlr = Mul(iml,imr)
do lra=norb_dz+1,norb_inn
  lma = lsm_inn(lra)
  if (lma /= imlr) cycle
  ! line=1 a&r<-->a^r
  call head_ar_at_given_orb(mh,lra)
  call link_c1_to_given_orb_coe(mh,lra+1,norb_inn)
  if (mh == 0) cycle
  call value_sort_ploop(mh,.true.,.true.,.false.)
  if (log_prod == 3) then
    linelp = 1
    mhlp = mh
    nlg1 = lra
    nlg2 = 0
    call ext_head_in_act()
  else
    call save_lp(1,mh,lra,0)
    lpblock = lpblock+1
  end if
end do

do lrai=norb_dz+1,norb_inn
  lsmi = lsm_inn(lrai)
  do lraj=lrai+1,norb_inn
    lsmj = lsm_inn(lraj)
    lsmij = Mul(lsmi,lsmj)
    lmk = Mul(lsmij,imlr)
    do lrak=lraj+1,norb_inn
      lsmk = lsm_inn(lrak)
      if (lmk /= lsmk) cycle
      ijk = lrai-norb_frz+ngw2(lraj-norb_frz)+ngw3(lrak-norb_frz)
      intpos = intind_ijka(ijk)
      ! line=4  a&r--b&r--b^r<-->a^r
      call head_ar_at_given_orb(mh,lrai)
      call link_c1_to_given_orb(mh,lrai+1,lraj-1)
      call link_b4_at_given_orb(mh)
      logic_br(1:mh) = .true.
      call link_c2_to_given_orb(mh,lraj+1,lrak-1)
      call link_b2_at_given_orb(mh)
      call link_c1_to_given_orb(mh,lrak+1,norb_inn)
      if (mh /= 0) then
        call value_sort_ploop(mh,.false.,.true.,.true.)
        if (log_prod == 3) then
          linelp = 4
          mhlp = mh
          nlg1 = intpos
          nlg2 = 0
          call ext_head_in_act()
        else
          call save_lp(4,mh,intpos,0)
          lpblock = lpblock+1
        end if
      end if
      ! line=7 a&r--b&l--b^l<-->a^r
      call head_ar_at_given_orb(mh,lrai)
      call link_c1_to_given_orb(mh,lrai+1,lraj-1)
      call link_b3_at_given_orb(mh)
      logic_br(1:mh) = .true.
      call link_c2_to_given_orb(mh,lraj+1,lrak-1)
      call link_b1_at_given_orb(mh)
      call link_c1_to_given_orb(mh,lrak+1,norb_inn)
      if (mh == 0) cycle
      call value_sort_ploop(mh,.false.,.true.,.true.)
      if (log_prod == 3) then
        linelp = 7
        mhlp = mh
        nlg1 = intpos
        nlg2 = 0
        call ext_head_in_act()
      else
        call save_lp(7,mh,intpos,0)
        lpblock = lpblock+1
      end if
    end do
  end do
end do
do lrai=norb_dz+2,norb_inn
  lmai = lsm_inn(lrai)
  if (lmai /= imlr) cycle
  do lrak=norb_dz+1,lrai-1
    ! line=10 d&rr--b^r<-->a^r
    call head_drr_at_given_orb(mh,lrak)
    logic_br(1:mh) = .true.
    call link_c2_to_given_orb(mh,lrak+1,lrai-1)
    call link_b2_at_given_orb(mh)
    call link_c1_to_given_orb(mh,lrai+1,norb_inn)
    if (mh /= 0) then
      call value_sort_ploop(mh,.false.,.true.,.true.)
      if (log_prod == 3) then
        linelp = 10
        mhlp = mh
        nlg1 = lrak
        nlg2 = lrai
        call ext_head_in_act()
      else
        call save_lp(10,mh,lrak,lrai)
        lpblock = lpblock+1
      end if
    end if
    ! line=12 d&rl--b^l<-->a^r
    call head_drl_at_given_orb(mh,lrak)
    call link_c2_to_given_orb(mh,lrak+1,lrai-1)
    call link_b1_at_given_orb(mh)
    call link_c1_to_given_orb(mh,lrai+1,norb_inn)
    if (mh == 0) cycle
    call value_sort_ploop(mh,.false.,.true.,.true.)
    if (log_prod == 3) then
      linelp = 12
      mhlp = mh
      nlg1 = lrak
      nlg2 = lrai
      call ext_head_in_act()
    else
      call save_lp(12,mh,lrak,lrai)
      lpblock = lpblock+1
    end if
  end do
end do

end subroutine lp_head_in_act_1
