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

subroutine lp12_arblbl_ext_calcuvalue(intentry,isma,nlp_value)

use gugaci_global, only: nlsm_ext, value_lpext, vint_ci, w0_sdplp, w0_sdplp25, w0g25, w1_sdplp, w1_sdplp25
use Constants, only: Two
use Definitions, only: iwp

implicit none
integer(kind=iwp), intent(in) :: intentry, isma
integer(kind=iwp), intent(out) :: nlp_value
integer(kind=iwp) :: ilpvalue, intpos, m_ia

w0_sdplp25 = (w0_sdplp-w1_sdplp)*w0g25
w1_sdplp25 = -Two*w0_sdplp*w0g25
intpos = intentry
ilpvalue = 0
do m_ia=1,nlsm_ext(isma)
  ilpvalue = ilpvalue+1
  value_lpext(ilpvalue) = w0_sdplp25*vint_ci(intpos+2)+w1_sdplp25*vint_ci(intpos)
  intpos = intpos+3

end do
nlp_value = ilpvalue

end subroutine lp12_arblbl_ext_calcuvalue
