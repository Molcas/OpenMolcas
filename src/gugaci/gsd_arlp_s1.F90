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

subroutine gsd_arlp_s1(lri)

use gugaci_global, only: icnt_base, intind_iaqq, isegdownwei, m_jd, norb_ext, norb_number, value_lpext, vint_ci, w0plp26, w0plp29, &
                         w0plp30
use Definitions, only: iwp

implicit none
integer(kind=iwp), intent(in) :: lri
integer(kind=iwp) :: ia0, iaqq, ic, ilwei, intoffset, intpos, iposint, is1orb, lrk

ia0 = (lri-1)*norb_ext
ic = m_jd

iaqq = ia0+ic
intpos = intind_iaqq(iaqq)

ilwei = icnt_base+isegdownwei-norb_ext+1
do is1orb=1,ic-1
  ! g30 -b^rd^rr
  lrk = norb_number(is1orb)
  intoffset = (lrk-1)*2
  iposint = intpos+intoffset
  value_lpext(ilwei) = vint_ci(iposint)*w0plp30
  ilwei = ilwei+1
end do

! g26 -a^r     610
lrk = norb_number(ic)
intoffset = (lrk-1)*2
iposint = intpos+intoffset
value_lpext(ilwei) = vint_ci(iposint)*w0plp26
ilwei = ilwei+1

! g29 -dl^ra^l
do is1orb=ic+1,norb_ext
  lrk = norb_number(is1orb)
  intoffset = (lrk-1)*2
  iposint = intpos+intoffset
  value_lpext(ilwei) = vint_ci(iposint)*w0plp29
  ilwei = ilwei+1
end do

end subroutine gsd_arlp_s1
