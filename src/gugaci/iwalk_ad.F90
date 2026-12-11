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

function iwalk_ad(jdbl,jext,iwa,iwd)

use gugaci_global, only: iseg_downwei, iw_sta, jpad_upwei, log_prod
use Definitions, only: iwp

implicit none
integer(kind=iwp) :: iwalk_ad
integer(kind=iwp), intent(in) :: jdbl, jext, iwa, iwd
integer(kind=iwp) :: ioff, isegdown, iwup

if (log_prod == 3) then
  ! mrpt2
  ioff = 0
  if (jext == 1) ioff = iw_sta(jdbl,jext)
  iwup = jpad_upwei(jdbl)
  isegdown = iseg_downwei(jext)
  iwalk_ad = (iwa*iwup+iwd)*isegdown+ioff
else
  ! mrci
  iwup = jpad_upwei(jdbl)
  isegdown = iseg_downwei(jext)
  iwalk_ad = (iwa*iwup+iwd)*isegdown+iw_sta(jdbl,jext)
end if

end function iwalk_ad
