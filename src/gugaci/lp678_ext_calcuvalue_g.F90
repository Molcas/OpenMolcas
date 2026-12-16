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

subroutine lp678_ext_calcuvalue_G(lri,lrk,isma,nlp_value)

use gugaci_global, only: ibsm_ext, iesm_ext, index_lpext, index_lpext1, nlsm_ext, norb_number, value_lpext, w0_sdplp, w0_sdplp25, &
                         w0g25
use Definitions, only: iwp

implicit none
integer(kind=iwp), intent(in) :: lri, lrk, isma
integer(kind=iwp), intent(out) :: nlp_value
integer(kind=iwp) :: ia, iaend, iasta, ilpvalue, lra, nxo

w0_sdplp25 = w0_sdplp*w0g25
ilpvalue = 0
iasta = ibsm_ext(isma)
iaend = iesm_ext(isma)
do ia=iasta,iaend
  LRA = norb_number(ia)
  ilpvalue = ilpvalue+1
  call TRANS_IJKL_INTPOS(LRA,LRK,LRI,LRK,NXO)
  index_lpext(ilpvalue) = NXO
  value_lpext(ilpvalue) = w0_sdplp25
  index_lpext1(ilpvalue) = 0
end do
nlp_value = nlsm_ext(isma)

end subroutine lp678_ext_calcuvalue_G
