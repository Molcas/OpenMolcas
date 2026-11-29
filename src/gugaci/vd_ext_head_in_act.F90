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

subroutine vd_ext_head_in_act()

use gugaci_global, only: imr, linelp, logic_dh, nlg1, nlg2
use Definitions, only: iwp

implicit none
integer(kind=iwp) :: intpos, isma, lri, lrj

logic_dh = .false.

lri = nlg1
lrj = nlg2
intpos = nlg1
isma = imr
select case (linelp)
  case (2)
    ! linelp=2 a&r--d&l^r<-->a^l
    call ar_drl_ext_al_new(26,lri,lrj)
  case (6)
    ! linelp=6 a&r--b&l--b^r<-->a^l
    call ar_bl_br_ext_al_new(26,intpos,isma,1)
  case (11)
    ! linelp=11 d&rl--b^r<-->a^l
    call drl_br_ext_al_new(26,lri,lrj)   ! start
end select

end subroutine vd_ext_head_in_act
