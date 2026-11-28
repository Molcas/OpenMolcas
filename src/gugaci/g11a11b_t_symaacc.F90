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

subroutine g11a11b_t_symaacc(isma,ismc,ic,id)

use Index_Functions, only: nTri_Elem
use gugaci_global, only: ibsm_ext, icnt_base, iesm_ext, ip4_abcd_ext_base, iwt_orb_ext, jp2, jp3, m_jc, m_jd, ngw2, nlsm_ext, &
                         value_lpext, vint_ci
use Definitions, only: iwp

implicit none
integer(kind=iwp), intent(in) :: isma, ismc, ic, id
integer(kind=iwp) :: ia, iaend, iasta, ib, ibdpos, ibsta, ilwei, ipos_intbasetmp, iposint, ipsmabc, ja, num_smab

ipsmabc = isma+jp2(isma)+jp3(ismc)
ipos_intbasetmp = ip4_abcd_ext_base(ipsmabc)
num_smab = nlsm_ext(isma)
num_smab = nTri_Elem(num_smab-1)*3
ibsta = ibsm_ext(ismc)
iasta = ibsm_ext(isma)
iaend = iesm_ext(isma)

ibdpos = NGW2(m_jd)
ipos_intbasetmp = ipos_intbasetmp+ibdpos*num_smab+NGW2(m_jc)*3
do ib=ibsta,id-1
  iposint = ipos_intbasetmp
  ilwei = icnt_base+iwt_orb_ext(iasta,ib)
  do ia=iasta,ic-1
    value_lpext(ilwei) = vint_ci(iposint)-vint_ci(iposint+2)
    ilwei = ilwei+1
    iposint = iposint+3
  end do
  ipos_intbasetmp = ipos_intbasetmp+num_smab
end do

ipos_intbasetmp = ip4_abcd_ext_base(ipsmabc)
ibdpos = NGW2(m_jd)
ipos_intbasetmp = ipos_intbasetmp+ibdpos*num_smab+m_jc*3
do ib=ibsta,id-1
  iposint = ipos_intbasetmp
  ja = m_jc
  ilwei = icnt_base+iwt_orb_ext(ic+1,ib)
  do ia=ic+1,iaend
    ja = ja+1
    iposint = ipos_intbasetmp+NGW2(ja)*3-3
    value_lpext(ilwei) = vint_ci(iposint)-vint_ci(iposint+1)
    ilwei = ilwei+1
  end do
  ipos_intbasetmp = ipos_intbasetmp+num_smab
end do

end subroutine g11a11b_t_symaacc
