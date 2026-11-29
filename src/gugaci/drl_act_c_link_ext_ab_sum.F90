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

subroutine drl_act_c_link_ext_ab_sum(lin,lri,lrj)

use Definitions, only: iwp

implicit none
integer(kind=iwp), intent(in) :: lin, lri, lrj

if (lin == 1) call drl_ss_sum(lri,lrj)
if (lin == 11) call drl_tt_sum(lri,lrj)

end subroutine drl_act_c_link_ext_ab_sum
