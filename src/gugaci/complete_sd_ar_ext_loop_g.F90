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

subroutine complete_sd_ar_ext_loop_g(ilwei,irwei,isdownwei)

use gugaci_global, only: icano_nnend, icano_nnsta, index_lpext, index_lpext1, value_lpext, value_lpext1, vector1, vector2
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: ilwei, irwei, isdownwei
integer(kind=iwp) :: ilpvalue, indexlp, indexlp1, mm, mm0, mmtmp, nn, nntmp
real(kind=wp) :: valuelp, valuelp1

!write(u6,*) 'sd_test 2/2','  td_test_2/2 2'
ilpvalue = 0
mm0 = ilwei
nn = irwei+icano_nnsta-1
do nntmp=icano_nnsta,icano_nnend
  nn = nn+1
  mm = mm0
  do mmtmp=1,isdownwei
    ilpvalue = ilpvalue+1
    mm = mm+1
    indexlp = index_lpext(ilpvalue)
    valuelp = value_lpext(ilpvalue)
    vector2(indexlp) = vector2(indexlp)+vector1(mm)*vector1(nn)*valuelp
    indexlp1 = index_lpext1(ilpvalue)
    if (indexlp1 /= 0) then

      valuelp1 = value_lpext1(ilpvalue)
      vector2(indexlp1) = vector2(indexlp1)+vector1(mm)*vector1(nn)*valuelp1
    end if
  end do
end do
!write(u6,*) 'out sd 2'

end subroutine complete_sd_ar_ext_loop_g
