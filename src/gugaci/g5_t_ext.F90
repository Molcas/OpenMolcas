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

subroutine g5_t_ext(ismd,ic,id)

use gugaci_global, only: ibsm_ext, icnt_base, ip2_aa_ext_base, ip3_abd_ext_base, iwt_orb_ext, np3_abd_ext, value_lpext, vint_ci
use Definitions, only: iwp

implicit none
integer(kind=iwp), intent(in) :: ismd, ic, id
integer(kind=iwp) :: ib, ibsta, ilwei, ipos_g5, ipos_intbasetmp, iposint

ipos_intbasetmp = ip3_abd_ext_base+(ic-1)*np3_abd_ext
ibsta = ibsm_ext(ismd)
do ib=max(ic+1,ibsta),id-1
  ipos_g5 = iwt_orb_ext(ib,id)-1            !severe_new_error
  iposint = ipos_intbasetmp+ipos_g5*2         !severe_new_error
  ilwei = icnt_base+iwt_orb_ext(ic,ib)
  value_lpext(ilwei) = vint_ci(iposint+1)-vint_ci(iposint)+vint_ci(ip2_aa_ext_base+ipos_g5)
end do

end subroutine g5_t_ext
