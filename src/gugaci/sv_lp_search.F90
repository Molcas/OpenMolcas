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

subroutine sv_lp_search(npl)

use gugaci_global, only: idisk_array, idisk_lp, iml, imr, lp_count, lpblock, lpblock_sv, mhsum, ng_sm
use Definitions, only: iwp, u6

implicit none
integer(kind=iwp), intent(inout) :: npl
integer(kind=iwp) :: iml_

mhsum = 0
lpblock = 0
lp_count(1:22) = 0
idisk_array(10) = idisk_lp

imr = 1
do iml_=1,ng_sm
  iml = iml_
  call act_lp_search(4,4,1)     !id=4
end do
lpblock_sv = lpblock
npl = npl+mhsum
write(u6,'(a15,2i10)') 'sv:',lpblock,mhsum !,idisk_array(10),idisk_l

end subroutine sv_lp_search
