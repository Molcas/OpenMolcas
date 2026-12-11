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

subroutine gdv_sequence_extspace1_g(ilw,irw,n)

use gugaci_global, only: dm1tmp, ilsegdownwei, index_lpext3, index_lpext4, index_lpext5, value_lpext3, value_lpext4, value_lpext5, &
                         vector1, vector2
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: ilw, irw, n
integer(kind=iwp) :: ilpvalue, indexlp2, indexlp3, indexlp4, mm, nii, nn
real(kind=wp) :: valuelp2, valuelp3, valuelp4

mm = ilw
nn = irw+1

do ilpvalue=1,ilsegdownwei
  mm = mm+1
  indexlp2 = index_lpext5(ilpvalue)
  valuelp2 = value_lpext5(ilpvalue)
  dm1tmp(indexlp2) = dm1tmp(indexlp2)+vector1(mm)*vector1(nn)*valuelp2

  do nii=1,n
    indexlp3 = index_lpext3(ilpvalue,nii)
    !if (indexlp3 /= 0) then
    valuelp3 = value_lpext3(ilpvalue,nii)
    vector2(indexlp3) = vector2(indexlp3)+vector1(mm)*vector1(nn)*valuelp3
    !end if

    indexlp4 = index_lpext4(ilpvalue,nii)
    if (indexlp4 /= 0) then
      valuelp4 = value_lpext4(ilpvalue,nii)
      vector2(indexlp4) = vector2(indexlp4)+vector1(mm)*vector1(nn)*valuelp4
    end if
  end do
end do

end subroutine gdv_sequence_extspace1_g
