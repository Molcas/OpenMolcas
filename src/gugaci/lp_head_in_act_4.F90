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

subroutine lp_head_in_act_4()

use gugaci_global, only: iml, imr, linelp, log_prod, logic_br, lpblock, lsm_inn, mhlp, nlg1, nlg2, norb_dz, norb_inn
use Symmetry_Info, only: Mul
use Definitions, only: iwp

implicit none
integer(kind=iwp) :: imlr, lra, lrai, lraj, lsmi, lsmij, lsmj, mh

imlr = Mul(iml,imr)

do lra=norb_dz+1,norb_inn
  ! line=8 d&rr-
  call head_drr_at_given_orb(mh,lra)
  logic_br(1:mh) = .true.
  call link_c2_to_given_orb(mh,lra+1,norb_inn)
  if (mh == 0) cycle
  call value_sort_ploop(mh,.false.,.true.,.true.)
  if (log_prod == 3) then
    linelp = 8
    mhlp = mh
    nlg1 = lra
    nlg2 = 0
    call ext_head_in_act()
  else
    call save_lp(8,mh,lra,0)
    lpblock = lpblock+1
  end if
end do
do lrai=norb_dz+1,norb_inn
  lsmi = lsm_inn(lrai)
  do lraj=lrai+1,norb_inn
    lsmj = lsm_inn(lraj)
    lsmij = Mul(lsmi,lsmj)
    if (lsmij /= imlr) cycle
    call head_ar_at_given_orb(mh,lrai)
    call link_c1_to_given_orb(mh,lrai+1,lraj-1)
    call link_b4_at_given_orb(mh)
    logic_br(1:mh) = .true.
    call link_c2_to_given_orb(mh,lraj+1,norb_inn)
    if (mh == 0) cycle
    call value_sort_ploop(mh,.false.,.true.,.true.)
    if (log_prod == 3) then
      linelp = 3
      mhlp = mh
      nlg1 = lrai
      nlg2 = lraj
      call ext_head_in_act()
    else
      call save_lp(3,mh,lrai,lraj)
      lpblock = lpblock+1
    end if
  end do
end do

end subroutine lp_head_in_act_4
