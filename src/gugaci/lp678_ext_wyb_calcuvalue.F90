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

! lp7_ar_drl,lp7_drr_br,lp8_drl_br

subroutine lp678_ext_wyb_calcuvalue(lri,lrk,isma,nlp_value)

use gugaci_global, only: ibsm_ext, iesm_ext, intind_iaqq, nlsm_ext, norb_ext, value_lpext, vint_ci, w0_sdplp, w0_sdplp25, w0g25
use Definitions, only: iwp

implicit none
integer(kind=iwp), intent(in) :: lri, lrk, isma
integer(kind=iwp), intent(out) :: nlp_value
integer(kind=iwp) :: ia, ia0, iaend, iaqq, iasta, ilpvalue, intoffset, intpos, iposint

w0_sdplp25 = w0_sdplp*w0g25
ia0 = (lri-1)*norb_ext
intoffset = (lrk-1)*2
ilpvalue = 0
iasta = ibsm_ext(isma)
iaend = iesm_ext(isma)
do ia=iasta,iaend
  iaqq = ia0+ia
  intpos = intind_iaqq(iaqq)
  iposint = intpos+intoffset
  ilpvalue = ilpvalue+1
  value_lpext(ilpvalue) = w0_sdplp25*vint_ci(iposint)
end do
nlp_value = nlsm_ext(isma)

end subroutine lp678_ext_wyb_calcuvalue
