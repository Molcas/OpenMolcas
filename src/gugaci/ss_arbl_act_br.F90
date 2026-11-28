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

subroutine ss_arbl_act_br(lin,lra)
!=======================================================================
! ss(1-3)  ar(13)-bl(20)-
! ss(1-6)  (11)-ar(23)-bl(32)-
! ss(1-7)  ar(13)-c'(21)-bl(32)-
! ss(1-8)  ar(13)-c'(22)-bl(31)-
! ss(1-9)  ar(23)-c'(11)-bl(32)-
! ss(1-11) ar(13)-bl(31)-c"(22)-
! ss(1-12) ar(13)-bl(32)-c"(21)-
! ss(1-13) ar(23)-bl(31)-c"(12)-
!=======================================================================

use gugaci_global, only: iml, imr, intind_ijka, ngw2, ngw3, norb_dz, norb_frz
use Symmetry_Info, only: Mul
use Definitions, only: iwp

implicit none
integer(kind=iwp), intent(in) :: lin, lra
integer(kind=iwp) :: ijk, intpos, isma, lri, lrj, nk

isma = Mul(iml,imr)
do lri=norb_frz+1,norb_dz
  do lrj=lri+1,norb_dz
    ijk = lri-norb_frz+ngw2(lrj-norb_frz)+ngw3(lra-norb_frz)
    intpos = intind_ijka(ijk)
    !-------------------------------------------------------------------
    call ss2_ext(lri,lrj,nk)
    if (nk /= 0) call ar_bl_br_ext_al_new(lin,intpos,isma,1)
    call ss4_ext(lri,lrj,nk)
    if (nk /= 0) call ar_bl_br_ext_al_new(lin,intpos,isma,1)
    call ss5_ext(lri,lrj,nk)
    if (nk /= 0) call ar_bl_br_ext_al_new(lin,intpos,isma,nk)
    call ss10_ext(lri,lrj,nk)
    if (nk /= 0) call ar_bl_br_ext_al_new(lin,intpos,isma,nk)
    call ss14_ext(lri,lrj,nk)
    if (nk /= 0) call ar_bl_br_ext_al_new(lin,intpos,isma,nk)
    !-------------------------------------------------------------------
  end do
end do

end subroutine ss_arbl_act_br
