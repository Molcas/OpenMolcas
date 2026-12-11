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

subroutine dt_ext_head_in_act()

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
  case default ! (2)
    ! linelp=2 a&r--d&l^r<-->a^l
    call ar_drl_ext_al_new(14,lri,lrj)
  case (6)
    ! linelp=6 a&r--b&l--b^r<-->a^l
    call ar_bl_br_ext_al_new(14,intpos,isma,1)
  case (11)
    ! linelp=11 d&rl--b^r<-->a^l
    call drl_br_ext_al_new(14,lri,lrj)   ! start
  case (1,3:5,7:10,12)
end select

end subroutine dt_ext_head_in_act
