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

subroutine g1112_symaaaa(isma,ic,id)

use gugaci_global, only: ibsm_ext, icnt_base, ip4_abcd_ext_base, iwt_orb_ext, jp2, jp3, m_jc, m_jd, ngw2, ngw3, ngw4, value_lpext, &
                         vint_ci
use Definitions, only: iwp

implicit none
integer(kind=iwp), intent(in) :: isma, ic, id
integer(kind=iwp) :: ia, iabcdpos_11b, iasta, ib, ibcdpos_11a, ibcdpos_11b, ibsta, icdpos_11a, icdpos_11b, icdpos_12, ilwei, &
                     ipos_intbasetmp, iposint, ipsmabc, ja, jb

ipsmabc = isma+jp2(isma)+jp3(isma)
ipos_intbasetmp = ip4_abcd_ext_base(ipsmabc)

icdpos_12 = NGW4(m_jd)+NGW3(m_jc)
iasta = ibsm_ext(isma)
ibsta = iasta+1
ilwei = icnt_base+iwt_orb_ext(iasta,ibsta)    !need checking
iposint = ipos_intbasetmp+icdpos_12*3         !-3 unnecessary ?
do ib=ibsta,ic-1
  !jb = jb+1
  do ia=iasta,ib-1
    value_lpext(ilwei) = vint_ci(iposint+1)+vint_ci(iposint+2)
    ilwei = ilwei+1
    iposint = iposint+3
  end do
end do

icdpos_11a = NGW4(m_jd)+NGW2(m_jc)
jb = m_jc
do ib=ic+1,id-1
  jb = jb+1
  ibcdpos_11a = icdpos_11a+NGW3(jb)
  iposint = ipos_intbasetmp+ibcdpos_11a*3
  ilwei = icnt_base+iwt_orb_ext(iasta,ib)
  do ia=iasta,ic-1
    value_lpext(ilwei) = vint_ci(iposint)+vint_ci(iposint+2)
    ilwei = ilwei+1
    iposint = iposint+3
  end do
end do

icdpos_11b = NGW4(m_jd)+m_jc
jb = m_jc+1
do ib=ic+2,id-1
  jb = jb+1
  ibcdpos_11b = icdpos_11b+NGW3(jb)
  ja = m_jc
  ilwei = icnt_base+iwt_orb_ext(ic+1,ib)
  do ia=ic+1,ib-1
    ja = ja+1
    iabcdpos_11b = ibcdpos_11b+NGW2(ja)
    iposint = ipos_intbasetmp+iabcdpos_11b*3-3
    value_lpext(ilwei) = vint_ci(iposint)+vint_ci(iposint+1)
    ilwei = ilwei+1
  end do
end do

end subroutine g1112_symaaaa
