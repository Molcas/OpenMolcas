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

subroutine inn_ext_sv_loop_unpack_g(ilw,irw)

use gugaci_global, only: ilsegdownwei, index_lpext, index_lpext1, value_lpext, value_lpext1, vector1, vector2
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: ilw, irw
integer(kind=iwp) :: iij, indexlp, indexlp1, mm, nn
real(kind=wp) :: valuelp, valuelp1

mm = ilw
nn = irw+1
do iij=1,ilsegdownwei
  mm = mm+1
  indexlp = index_lpext(iij)
  !if (indexlp /= 0) then
  valuelp = value_lpext(iij)
  vector2(indexlp) = vector2(indexlp)+vector1(mm)*vector1(nn)*valuelp
  !end if
  indexlp1 = index_lpext1(iij)
  if (indexlp1 /= 0) then
    valuelp1 = value_lpext1(iij)
    vector2(indexlp1) = vector2(indexlp1)+vector1(mm)*vector1(nn)*valuelp1
  end if
end do

end subroutine inn_ext_sv_loop_unpack_g
