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
! Copyright (C) 2007, Bingbing Suo                                     *
!***********************************************************************

subroutine complete_sd_ar_ext_loop(ilweiin,irweiin,isdownwei)
!***********************************************************************
! 26 feb 2007 - revised

use gugaci_global, only: icano_nnend, icano_nnsta, indx, mcroot, value_lpext, vector1, vector2
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: ilweiin, irweiin, isdownwei
integer(kind=iwp) :: ilpvalue, ilwei, irot, irtidx, irwei, mm, mm0, mmtmp, nn, nntmp
real(kind=wp) :: vlptmp, vlptmp1

!write(u6,*) 'sd_test 2/2','  td_test_2/2 012'

do irot=1,mcroot
  irtidx = indx(irot)
  ilwei = ilweiin+irtidx
  irwei = irweiin+irtidx

  ilpvalue = 0
  mm0 = ilwei
  nn = irwei+icano_nnsta-1
  do nntmp=icano_nnsta,icano_nnend
    nn = nn+1
    mm = mm0
    vlptmp1 = vector1(nn)
    vlptmp = vector2(nn)
    do mmtmp=1,isdownwei
      ilpvalue = ilpvalue+1
      mm = mm+1
      vector2(mm) = vector2(mm)+vlptmp1*value_lpext(ilpvalue)
      vlptmp = vlptmp+vector1(mm)*value_lpext(ilpvalue)
    end do
    vector2(nn) = vlptmp
  end do
end do

end subroutine complete_sd_ar_ext_loop
