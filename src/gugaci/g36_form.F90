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

subroutine g36_form(isma,ismb,ismlink,iii)

use gugaci_global, only: ibsm_ext, iesm_ext, iwt_orb_ext, lpext_wei
use Definitions, only: iwp

implicit none
integer(kind=iwp), intent(in) :: isma, ismb, ismlink
integer(kind=iwp), intent(inout) :: iii
integer(kind=iwp) :: ia, iaend, iasta, ib, ibend, ibsta, icsta, ilinkend, ilinksta, nlinkorb

ibsta = ibsm_ext(ismb)
ibend = iesm_ext(ismb)
iasta = ibsm_ext(isma)
iaend = iesm_ext(isma)
ilinksta = ibsm_ext(ismlink)
ilinkend = iesm_ext(ismlink)
if (isma == ismlink) iasta = iasta+1
if (ismb == isma) ibsta = ibsta+1
if (ismb == ismlink) ibsta = ibsta+1

do ib=ibsta,ibend
  do ia=iasta,min(iaend,ib-1)
    icsta = ilinksta
    nlinkorb = min(ilinkend,ia-1)-ilinksta+1
    if (nlinkorb <= 0) cycle
    lpext_wei(iii) = iwt_orb_ext(icsta,ia)
    lpext_wei(iii+1) = iwt_orb_ext(icsta,ib)
    lpext_wei(iii+2) = iwt_orb_ext(ia,ib)
    lpext_wei(iii+3) = nlinkorb
    iii = iii+4
  end do
end do

end subroutine g36_form
