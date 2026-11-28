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

!=======================================================================
! have computed vlop0 and vlop1, link to extern space
! (ss, st, ts, tt)
! lin type of the act-ext space node
! lri index of drl
!=======================================================================

subroutine drl_act_c_link_ext_ab(lin,lri)

use Definitions, only: iwp

implicit none
integer(kind=iwp), intent(in) :: lin, lri

if (lin == 1) call drl_ss_ext(lri)
if (lin == 2) call drl_st_ext(lri)
if (lin == 3) call drl_ts_ext(lri)
if (lin == 11) call drl_tt_ext(lri)

end subroutine drl_act_c_link_ext_ab
