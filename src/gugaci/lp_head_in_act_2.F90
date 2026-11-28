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

subroutine lp_head_in_act_2()      !for vd,dt,ds

use gugaci_global, only: iml, imr, intind_ijka, linelp, log_prod, logic_br, lpblock, lsm_inn, mhlp, ngw2, ngw3, nlg1, nlg2, &
                         norb_dz, norb_frz, norb_inn
use Symmetry_Info, only: Mul
use Definitions, only: iwp

implicit none
integer(kind=iwp) :: ijk, imlr, intpos, lma, lmai, lmk, lra, lrai, lraj, lrak, lrd, lsmi, lsmij, lsmj, lsmk, mh

imlr = Mul(iml,imr)

do lra=norb_dz+1,norb_inn
  lma = lsm_inn(lra)
  if (lma /= imlr) cycle
  do lrd=lra+1,norb_inn
    ! line=2 a&r--d&l^r<-->a^l
    call head_ar_at_given_orb(mh,lra)
    call link_c1_to_given_orb(mh,lra+1,lrd-1)
    call link_d10_at_given_orb(mh)
    call link_c1_to_given_orb(mh,lrd+1,norb_inn)
    if (mh == 0) cycle
    call value_sort_ploop(mh,.false.,.true.,.false.)
    if (log_prod == 3) then
      linelp = 2
      mhlp = mh
      nlg1 = lra
      nlg2 = lrd
      !call print_lp()
      call ext_head_in_act()
    else
      linelp = 2
      mhlp = mh
      nlg1 = lra
      nlg2 = lrd
      !call print_lp()
      call save_lp(2,mh,lra,lrd)
      lpblock = lpblock+1
    end if
  end do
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
      ! line=6  a&r--b&l--b^r<-->a^l
      call head_ar_at_given_orb(mh,lrai)
      call link_c1_to_given_orb(mh,lrai+1,lraj-1)
      call link_b3_at_given_orb(mh)
      logic_br(1:mh) = .true.
      call link_c2_to_given_orb(mh,lraj+1,lrak-1)
      call link_b2_at_given_orb(mh)
      call link_c1_to_given_orb(mh,lrak+1,norb_inn)
      if (mh == 0) cycle
      call value_sort_ploop(mh,.false.,.true.,.true.)
      if (log_prod == 3) then
        linelp = 6
        mhlp = mh
        nlg1 = intpos
        nlg2 = 0
        !call print_lp()
        call ext_head_in_act()
      else
        call save_lp(6,mh,intpos,0)
        lpblock = lpblock+1
      end if
    end do
  end do
end do

do lrai=norb_dz+2,norb_inn
  lmai = lsm_inn(lrai)
  if (lmai /= imlr) cycle
  do lrak=norb_dz+1,lrai-1
    ! line=11 d&rl--b^r<-->a^l
    call head_drl_at_given_orb(mh,lrak)
    call link_c2_to_given_orb(mh,lrak+1,lrai-1)
    call link_b2_at_given_orb(mh)
    call link_c1_to_given_orb(mh,lrai+1,norb_inn)
    if (mh == 0) cycle
    call value_sort_ploop(mh,.false.,.true.,.true.)
    if (log_prod == 3) then
      linelp = 11
      mhlp = mh
      nlg1 = lrak
      nlg2 = lrai
      !call print_lp()
      call ext_head_in_act()
    else
      call save_lp(11,mh,lrak,lrai)
      lpblock = lpblock+1
    end if
  end do
end do

end subroutine lp_head_in_act_2
