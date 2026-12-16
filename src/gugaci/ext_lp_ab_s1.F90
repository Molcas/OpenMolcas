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

subroutine ext_lp_ab_s1(id)

use gugaci_global, only: ibsm_ext, icnt_base, iesm_ext, ip2_aa_ext_base, ip2_dd_ext_base, ip3_abd_ext_base, ng_sm, ngw2, &
                         np3_abd_ext, v_sqtwo, value_lpext, vint_ci
use Definitions, only: iwp

implicit none
integer(kind=iwp), intent(in) :: id
integer(kind=iwp) :: ia, iasta, ib, ibend, ibsta, ic, ilwei, ipos_intbasetmp, iposint, iposintaa, ismb

ipos_intbasetmp = ip3_abd_ext_base+(id-1)*np3_abd_ext
ilwei = icnt_base
iposintaa = ip2_aa_ext_base-1
iposint = ipos_intbasetmp
do ismb=1,ng_sm
  iasta = ibsm_ext(ismb)
  ibend = iesm_ext(ismb)
  ibsta = iasta+1
  do ib=ibsta,ibend
    do ia=iasta,ib-1
      iposintaa = iposintaa+1
      if ((ib == id) .or. (ia == id)) then
        ! g2   arar+ar(head)ar
        ilwei = ilwei+1
        value_lpext(ilwei) = v_sqtwo*(vint_ci(iposintaa)+vint_ci(iposint))
      else
        ! g6g7g8
        ilwei = ilwei+1
        value_lpext(ilwei) = v_sqtwo*vint_ci(iposint)
      end if
      iposint = iposint+2
    end do
  end do
end do
! g1
!lw = lw0
iposint = ip2_dd_ext_base+NGW2(id)
do ic=1,id-1
  ilwei = ilwei+1
  value_lpext(ilwei) = vint_ci(iposint)
  iposint = iposint+1
end do

end subroutine ext_lp_ab_s1
