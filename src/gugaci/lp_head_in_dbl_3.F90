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

subroutine lp_head_in_dbl_3(ide)      !for ide=0:dd,tt,ide=1:ss,id

use gugaci_global, only: iml, imr, jml, jmr, logic_br, lpblock, lsm_inn, norb_dz, norb_inn
use Symmetry_Info, only: Mul
use Definitions, only: iwp

implicit none
integer(kind=iwp), intent(in) :: ide
integer(kind=iwp) :: imlr, jmlr, lend, lra, lsma, lsmact, lsta, mh

imlr = Mul(iml,imr)
jmlr = Mul(jml,jmr)
lsmact = Mul(imlr,jmlr)
lsta = norb_dz+1
lend = norb_inn

if (imlr == jmlr) then       !!! imlr == 1

  ! line=14 -c"-
  if (jml == jmr) then
    logic_br(1) = .false.
    call link_c2_to_given_orb(mh,lsta,lend)
    if (mh /= 0) then
      call value_sort_ploop(mh,.true.,.true.,.true.)
      call save_lp(14,mh,0,1)
      lpblock = lpblock+1
    end if
  end if

  logic_br(1) = .true.
  call link_c2_to_given_orb(mh,lsta,lend)
  if (mh /= 0) then
    call value_sort_ploop(mh,.true.,.true.,.true.)
    call save_lp(14,mh,0,2)
    lpblock = lpblock+1
  end if

end if

do lra=norb_dz+1,norb_inn
  lsma = lsm_inn(lra)
  if (lsma /= lsmact) cycle

  ! line=17 -b&l-
  call link_c1_to_given_orb(mh,norb_dz+1,lra-1)
  call link_b3_at_given_orb(mh)        !b&l
  logic_br(1:mh) = .true.
  call link_c2_to_given_orb(mh,lra+1,norb_inn)
  if (mh == 0) cycle
  select case (ide)
    case (0)
      call value_sort_ploop(mh,.false.,.true.,.true.)
    case default ! (1)
      call value_sort_ploop(mh,.false.,.true.,.false.)    !ss
    case (2)
      call value_sort_ploop(mh,.false.,.false.,.true.)    !st,ts
  end select
  call save_lp(17,mh,lra,0)
  lpblock = lpblock+1

end do

end subroutine lp_head_in_dbl_3
