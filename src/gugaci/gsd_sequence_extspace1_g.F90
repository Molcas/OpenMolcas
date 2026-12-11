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

subroutine gsd_sequence_extspace1_g(iplplwei,iplprwei,n)

use gugaci_global, only: dm1tmp, index_lpext3, index_lpext4, index_lpext5, ivaluesta_g26, iweista_g25, iweista_g26, iweista_g28, &
                         logic_g25a, logic_g25b, logic_g26, logic_g28a, nint_g25, nint_g28, nwei_g25, nwei_g26, nwei_g28, v_sqtwo, &
                         value_lpext3, value_lpext4, value_lpext5, vector1, vector2
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: iplplwei, iplprwei, n
integer(kind=iwp) :: i, ilpvalue, indexlp2, indexlp3, indexlp4, itmp, mm, nii, nn, nn0
real(kind=wp) :: valuelp2, valuelp3, valuelp4

!write(u6,*) '  sd_test 1/2','  ds_test 0'

ilpvalue = 0
if (logic_g25a) then
  mm = iplplwei+iweista_g25-1
  nn0 = iplprwei
  do itmp=1,nint_g25
    ilpvalue = ilpvalue+1
    indexlp2 = index_lpext5(ilpvalue)
    valuelp2 = value_lpext5(ilpvalue)

    nn = nn0
    do i=1,nwei_g25
      mm = mm+1
      nn = nn+1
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
  end do
else if (logic_g25b) then
  mm = iplplwei+iweista_g25-1
  nn0 = iplprwei
  ilpvalue = ilpvalue+1
  do itmp=2,nint_g25
    ilpvalue = ilpvalue+1
    indexlp2 = index_lpext5(ilpvalue)
    valuelp2 = value_lpext5(ilpvalue)

    nn = nn0
    do i=1,itmp-1
      mm = mm+1
      nn = nn+1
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
  end do

  mm = iplplwei+iweista_g28-1
  nn = iplprwei
  nn = nn+1
  do itmp=2,nwei_g28
    nn = nn+1
    ilpvalue = 0
    do i=1,itmp-1
      ilpvalue = ilpvalue+1
      indexlp2 = index_lpext5(ilpvalue)
      valuelp2 = value_lpext5(ilpvalue)
      mm = mm+1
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
  end do
else if (logic_g28a) then
  mm = iplplwei+iweista_g28-1
  nn0 = iplprwei
  do nn=nn0+1,nn0+nwei_g28
    ilpvalue = 0
    do i=1,nint_g28
      ilpvalue = ilpvalue+1
      indexlp2 = index_lpext5(ilpvalue)
      valuelp2 = value_lpext5(ilpvalue)
      mm = mm+1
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
  end do
end if

if (logic_g26) then
  ilpvalue = ivaluesta_g26
  mm = iplplwei+iweista_g26
  nn0 = iplprwei
  do nn=nn0+1,nn0+nwei_g26
    ilpvalue = ilpvalue+1
    indexlp2 = index_lpext5(ilpvalue)
    valuelp2 = value_lpext5(ilpvalue)*v_sqtwo

    dm1tmp(indexlp2) = dm1tmp(indexlp2)+vector1(mm)*vector1(nn)*valuelp2
    do nii=1,n
      indexlp3 = index_lpext3(ilpvalue,nii)
      !if (indexlp3 /= 0) then
      valuelp3 = value_lpext3(ilpvalue,nii)*v_sqtwo
      vector2(indexlp3) = vector2(indexlp3)+vector1(mm)*vector1(nn)*valuelp3
      !end if
      indexlp4 = index_lpext4(ilpvalue,nii)
      if (indexlp4 /= 0) then
        valuelp4 = value_lpext4(ilpvalue,nii)*v_sqtwo
        vector2(indexlp4) = vector2(indexlp4)+vector1(mm)*vector1(nn)*valuelp4
      end if
    end do
    mm = mm+1
  end do
end if
!write(u6,*) 'out ds 0'

end subroutine gsd_sequence_extspace1_g
