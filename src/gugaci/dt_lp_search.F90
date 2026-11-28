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

subroutine dt_lp_search(npl)

use gugaci_global, only: idisk_array, idisk_lp, iml, imr, lp_count, lpblock, lpblock_dt, mhsum, ng_sm
use Definitions, only: iwp, u6

implicit none
integer(kind=iwp), intent(inout) :: npl
integer(kind=iwp) :: iml_, imr_

mhsum = 0
lpblock = 0
lp_count(1:22) = 0
idisk_array(4) = idisk_lp

do iml_=1,ng_sm
  iml = iml_
  do imr_=1,ng_sm
    imr = imr_
    call act_lp_search(2,2,3)      !id=2
  end do
end do
lpblock_dt = lpblock
npl = npl+mhsum
write(u6,'(a15,2i10)') 'dt:',lpblock,mhsum

end subroutine dt_lp_search
