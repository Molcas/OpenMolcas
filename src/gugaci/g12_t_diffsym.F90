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

subroutine g12_t_diffsym(isma,ismb,ismc)

use Index_Functions, only: nTri_Elem
use gugaci_global, only: ibsm_ext, icnt_base, iesm_ext, ip4_abcd_ext_base, iwt_orb_ext, jp2, jp3, m_jc, m_jd, ngw2, nlsm_ext, &
                         value_lpext, vint_ci
use Definitions, only: iwp

implicit none
integer(kind=iwp), intent(in) :: isma, ismb, ismc
integer(kind=iwp) :: ia, iaend, iasta, ib, ibend, ibsta, ilwei, ip2cd, ip3smabc, ipos_intbasetmp, iposint, nsma, num_smab

if (isma < ismb) then
  ip3smabc = isma+jp2(ismb)+jp3(ismc)
  ip2cd = m_jc+(m_jd-1)*nlsm_ext(ismc)   !severe_new_error_1206
  num_smab = nlsm_ext(isma)*nlsm_ext(ismb)  !need checking
  ipos_intbasetmp = ip4_abcd_ext_base(ip3smabc)+(ip2cd-1)*num_smab*3
  ibsta = ibsm_ext(ismb)
  ibend = iesm_ext(ismb)
  iasta = ibsm_ext(isma)
  iaend = iesm_ext(isma)
  ilwei = icnt_base+iwt_orb_ext(iasta,ibsta)    !need checking
  iposint = ipos_intbasetmp
  do ib=ibsta,ibend
    do ia=iasta,iaend
      value_lpext(ilwei) = vint_ci(iposint+1)-vint_ci(iposint+2)
      ilwei = ilwei+1
      iposint = iposint+3
    end do
  end do
else
  ip3smabc = isma+jp2(ismb)+jp3(ismc)
  ip2cd = m_jc+NGW2(m_jd)
  nsma = nlsm_ext(isma)
  num_smab = nTri_Elem(nsma-1)   !need checking
  ipos_intbasetmp = ip4_abcd_ext_base(ip3smabc)+(ip2cd-1)*num_smab*3
  ibsta = ibsm_ext(ismb)+1
  ibend = iesm_ext(ismb)
  iasta = ibsm_ext(isma)
  iaend = iesm_ext(isma)
  ilwei = icnt_base+iwt_orb_ext(iasta,ibsta)    !need checking
  iposint = ipos_intbasetmp
  do ib=ibsta,ibend
    do ia=iasta,ib-1
      value_lpext(ilwei) = vint_ci(iposint+1)-vint_ci(iposint+2)
      ilwei = ilwei+1
      iposint = iposint+3
    end do
  end do
end if

end subroutine g12_t_diffsym
