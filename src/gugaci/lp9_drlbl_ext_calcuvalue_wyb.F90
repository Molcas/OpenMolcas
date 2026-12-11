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

subroutine lp9_drlbl_ext_calcuvalue_wyb(lri,lrk,isma)

use gugaci_global, only: ibsm_ext, intind_iaqq, nlsm_ext, norb_ext, value_lpext, vint_ci, w0_sdplp, w0_sdplp25, w0g25, w1_sdplp, &
                         w1_sdplp25
use Constants, only: Two
use Definitions, only: iwp

implicit none
integer(kind=iwp), intent(in) :: lri, lrk, isma
integer(kind=iwp) :: ia, ia0, idorbint, ilpvalue, intpos, intposbase, ira, m_ia, next_sta

next_sta = ibsm_ext(isma)-1
w0_sdplp25 = (w0_sdplp-w1_sdplp)*w0g25
w1_sdplp25 = -Two*w0_sdplp*w0g25
ia0 = (lri-1)*norb_ext
idorbint = lrk*2-2
ilpvalue = 0
do m_ia=1,nlsm_ext(isma)
  ilpvalue = ilpvalue+1
  ira = m_ia+next_sta
  ia = ia0+ira
  intposbase = intind_iaqq(ia)
  intpos = intposbase+idorbint
  value_lpext(ilpvalue) = w0_sdplp25*vint_ci(intpos)+w1_sdplp25*vint_ci(intpos+1)
end do

end subroutine lp9_drlbl_ext_calcuvalue_wyb
