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
! lri index of ar
! lrj index of bl
!=======================================================================

subroutine arbl_act_c_link_ext_ab(lin,lri,lrj)

use Definitions, only: iwp

implicit none
integer(kind=iwp), intent(in) :: lin, lri, lrj

if (lin == 1) call ar_bl_ext_ss(lri,lrj,1)
if (lin == 2) call ar_bl_ext_st(lri,lrj,1)
if (lin == 3) call ar_bl_ext_ts(lri,lrj,1)
if (lin == 11) call ar_bl_ext_tt(lri,lrj,1)
if (lin == 10) call ar_br_sv_ext_br_ar(lri,lrj)
if (lin == 17) call ar_br_tv_ext_br_ar(lri,lrj)

end subroutine arbl_act_c_link_ext_ab
