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

subroutine g9_t_ext(ismd,ic,id)

use gugaci_global, only: ibsm_ext, icnt_base, ip2_aa_ext_base, ip3_abd_ext_base, iwt_orb_ext, np3_abd_ext, value_lpext, vint_ci
use Definitions, only: iwp

implicit none
integer(kind=iwp), intent(in) :: ismd, ic, id
integer(kind=iwp) :: ia, iasta, ilwei, ipos_g9, ipos_intbasetmp, iposint

ipos_intbasetmp = ip3_abd_ext_base+(ic-1)*np3_abd_ext
iasta = ibsm_ext(ismd)
ilwei = icnt_base+iwt_orb_ext(iasta,ic)
do ia=iasta,ic-1                     !severe_new_error
  ipos_g9 = iwt_orb_ext(ia,id)-1
  iposint = ipos_intbasetmp+ipos_g9*2      !severe_new_error
  value_lpext(ilwei) = vint_ci(iposint)-vint_ci(iposint+1)-vint_ci(ip2_aa_ext_base+ipos_g9)         !severe_new_
  ilwei = ilwei+1
end do

end subroutine g9_t_ext
