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

subroutine g11b_t_diffsym(isma,ismb,ismc)

use gugaci_global, only: ibsm_ext, icnt_base, iesm_ext, ip4_abcd_ext_base, iwt_orb_ext, jp2, jp3, m_jc, m_jd, nlsm_ext, &
                         value_lpext, vint_ci
use Definitions, only: iwp

implicit none
integer(kind=iwp), intent(in) :: isma, ismb, ismc
integer(kind=iwp) :: ia, iaend, iasta, ib, ibend, ibsta, ilwei, ipos_intbasetmp, iposint, ipsmabc, jcoffset, jdoffset, num_smab, &
                     numint_jc

ipsmabc = ismc+jp2(isma)+jp3(ismb)
ipos_intbasetmp = ip4_abcd_ext_base(ipsmabc)
jdoffset = (m_jd-1)*nlsm_ext(ismb)
jcoffset = m_jc-1
num_smab = nlsm_ext(isma)*nlsm_ext(ismc)*3
numint_jc = nlsm_ext(ismc)*3
ibsta = ibsm_ext(ismb)
ibend = iesm_ext(ismb)
iasta = ibsm_ext(isma)
iaend = iesm_ext(isma)
ilwei = icnt_base+iwt_orb_ext(iasta,ibsta)    !need checking
ipos_intbasetmp = ipos_intbasetmp+jdoffset*num_smab+jcoffset*3
do ib=ibsta,ibend
  iposint = ipos_intbasetmp      !+jcoffset*3
  do ia=iasta,iaend
    value_lpext(ilwei) = vint_ci(iposint)-vint_ci(iposint+1)
    ilwei = ilwei+1
    iposint = iposint+numint_jc
  end do
  ipos_intbasetmp = ipos_intbasetmp+num_smab
end do

end subroutine g11b_t_diffsym
