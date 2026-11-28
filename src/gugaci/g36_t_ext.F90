!***********************************************************************
! This file is part of OpenMolcas.                                     *
!                                                                      *
! OpenMolcas is free software; you can redistribute it and/or modify   *
! it under the terms of the GNU Lesser General Public License, v. 2.1. *
! OpenMolcas is distributed in the hope that it will be useful, but it *
! is provided "as is" and without any express or implied warranties.   *
! For more details see the full text of the license in the file        *
! LICENSE or in <http://www.gnu.org/licenses/>.                        *
!                                                                      *
! Copyright (C) 2009, Bingbing Suo                                     *
!***********************************************************************

subroutine g36_t_ext(ismc,ic,id)

use gugaci_global, only: ibsm_ext, icnt_base, ip2_aa_ext_base, ip3_abd_ext_base, iwt_orb_ext, np3_abd_ext, value_lpext, vint_ci
use Definitions, only: iwp

implicit none
integer(kind=iwp), intent(in) :: ismc, ic, id
integer(kind=iwp) :: ia, iasta, ilwei, ipos_g36, ipos_intbasetmp, iposint

ipos_intbasetmp = ip3_abd_ext_base+(id-1)*np3_abd_ext   !severe_new_
iasta = ibsm_ext(ismc)
ilwei = icnt_base+iwt_orb_ext(iasta,id)
do ia=iasta,ic-1
  ipos_g36 = iwt_orb_ext(ia,ic)-1
  iposint = ipos_intbasetmp+ipos_g36*2         !severe_new_error
  value_lpext(ilwei) = vint_ci(iposint+1)-vint_ci(iposint)+vint_ci(ip2_aa_ext_base+ipos_g36)
  ilwei = ilwei+1
end do

end subroutine g36_t_ext
