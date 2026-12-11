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

subroutine td_ext_head_in_act()

use gugaci_global, only: iml, imr, linelp, logic_dh, nlg1, nlg2
use Symmetry_Info, only: Mul
use Definitions, only: iwp

implicit none
integer(kind=iwp) :: intpos, isma, lri, lrj

logic_dh = .false.
lri = nlg1
lrj = nlg2
intpos = nlg1
isma = Mul(iml,imr)

select case (linelp)
  case default ! (1)
    ! line=1 a&r<-->a^r
    call ar_td_ext_ar(100,lri,lrj,isma)
    call ar_td_ext_rest(lri)
  case (4)
    ! line=4 a&r--b&r--b^r<-->a^r
    call ar_br_br_ext_ar_new(13,intpos,isma)
  case (7)
    ! line=7 a&r--b&l--b^l<-->a^r
    call ar_bl_bl_ext_ar_new(13,intpos,isma,1)
  case (10)
    ! line=10 d&rr--b^r<-->a^r
    call drr_br_ext_ar(13,lri,lrj)
  case (12)
    ! line=12 d&rl--b^l<-->a^r
    call drl_bl_ext_ar_new(13,lri,lrj)
  case (2:3,5:6,8:9,11)
end select

end subroutine td_ext_head_in_act
