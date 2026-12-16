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

subroutine ts_arbl_act_bl(lin,lra)
!=======================================================================
! ts(3) a&r-b^l-  act -b&l ............................................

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
    call ts1_ext(lri,lrj,nk)
    if (nk /= 0) call ar_bl_bl_ext_ar_new(lin,intpos,isma,1)
    call ts2_ext(lri,lrj,nk,1)
    if (nk /= 0) call ar_bl_bl_ext_ar_new(lin,intpos,isma,nk)
    call ts2_ext(lri,lrj,nk,-1)
    if (nk /= 0) call ar_bl_bl_ext_ar_new(lin,intpos,isma,nk)
    call ts4_ext(lri,lrj,nk)
    if (nk /= 0) call ar_bl_bl_ext_ar_new(lin,intpos,isma,nk)
  end do
end do

end subroutine ts_arbl_act_bl
