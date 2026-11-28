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

subroutine lp_head_in_dbl_2()      !for vd,dt,ds

use gugaci_global, only: iml, imr, jml, jmr, linelp, log_prod, logic_br, lpblock, lsm_inn, mhlp, ngw2, ngw3, nlg1, nlg2, norb_dz, &
                         norb_frz, norb_inn
use Symmetry_Info, only: Mul
use Definitions, only: iwp

implicit none
integer(kind=iwp) :: imlr, jk, jmlr, lend, lra, lrai, lraj, lsma, lsmact, lsmi, lsmij, lsmj, lsta, mh

imlr = Mul(iml,imr)
jmlr = Mul(jml,jmr)
lsmact = Mul(imlr,jmlr)
lsta = norb_dz+1
lend = norb_inn

if (imlr == jmlr) then       !!! imlr == 1

  ! line=13 -c'-
  call link_c1_to_given_orb_coe(mh,lsta,lend)
  if (mh /= 0) then
    call value_sort_ploop(mh,.true.,.true.,.true.)
    if (log_prod == 3) then
      ! mrpt2, do not save loop
      linelp = 13
      mhlp = mh
      nlg1 = 0
      nlg2 = 0
      call ext_head_in_dbl()
    else
      call save_lp(13,mh,0,0)
      lpblock = lpblock+1
    end if
  end if
end if

! line=16 -b^r-
do lra=norb_dz+1,norb_inn
  lsma = lsm_inn(lra)

  if (lsma == lsmact) then

    if (jml == jmr) then
      logic_br(1) = .false.
      call link_c2_to_given_orb(mh,norb_dz+1,lra-1)
      call link_b2_at_given_orb(mh)        !b^r
      call link_c1_to_given_orb(mh,lra+1,norb_inn)
      if (mh /= 0) then
        call value_sort_ploop(mh,.false.,.true.,.true.)
        if (log_prod == 3) then
          linelp = 16
          mhlp = mh
          nlg1 = lra
          nlg2 = 1
          call ext_head_in_dbl()
        else
          call save_lp(16,mh,lra,1)
          lpblock = lpblock+1
        end if
      end if
    end if

    logic_br(1) = .true.
    call link_c2_to_given_orb(mh,norb_dz+1,lra-1)
    call link_b2_at_given_orb(mh)        !b^r
    call link_c1_to_given_orb(mh,lra+1,norb_inn)
    if (mh /= 0) then
      call value_sort_ploop(mh,.false.,.true.,.true.)
      if (log_prod == 3) then
        linelp = 16
        mhlp = mh
        nlg1 = lra
        nlg2 = 2
        call ext_head_in_dbl()
      else
        call save_lp(16,mh,lra,2)
        lpblock = lpblock+1
      end if
    end if

  end if

  ! line=19 -d&r^l-
  call link_c1_to_given_orb(mh,norb_dz+1,lra-1)
  call link_d10_at_given_orb(mh)
  call link_c1_to_given_orb(mh,lra+1,norb_inn)
  if (mh == 0) cycle
  call value_sort_ploop(mh,.true.,.true.,.true.)
  if (log_prod == 3) then
    linelp = 19
    mhlp = mh
    nlg1 = lra
    nlg2 = 0
    call ext_head_in_dbl()
  else
    call save_lp(19,mh,lra,0)
    lpblock = lpblock+1
  end if
end do

do lrai=norb_dz+1,norb_inn-1
  lsmi = lsm_inn(lrai)
  do lraj=lrai+1,norb_inn
    lsmj = lsm_inn(lraj)
    lsmij = Mul(lsmi,lsmj)
    if (lsmij /= lsmact) cycle
    jk = ngw2(lrai-norb_frz)+ngw3(lraj-norb_frz)

    ! line=21 -b&l-b^r-
    call link_c1_to_given_orb(mh,norb_dz+1,lrai-1)
    call link_b3_at_given_orb(mh)        !b&l
    logic_br(1:mh) = .true.
    call link_c2_to_given_orb(mh,lrai+1,lraj-1)
    call link_b2_at_given_orb(mh)        !b^r
    call link_c1_to_given_orb(mh,lraj+1,norb_inn)
    if (mh == 0) cycle
    call value_sort_ploop(mh,.false.,.true.,.true.)
    if (log_prod == 3) then
      linelp = 21
      mhlp = mh
      nlg1 = jk
      nlg2 = 0
      call ext_head_in_dbl()
    else
      call save_lp(21,mh,jk,0)
      lpblock = lpblock+1
    end if
  end do
end do

end subroutine lp_head_in_dbl_2
