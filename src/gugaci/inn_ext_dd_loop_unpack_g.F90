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

subroutine inn_ext_dd_loop_unpack_g(iplplwei,iplprwei)

use gugaci_global, only: ildownwei_segdd, index_lpext, index_lpext1, int_dd_drl, irdownwei_segdd, logic_g49a, logic_g49b, &
                         logic_g50, value_lpext, value_lpext1, vector1, vector2
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: iplplwei, iplprwei
integer(kind=iwp) :: i, icle, ii, ildownwei, indexlp, indexlp1, irdownwei, j, mm, mm0, nn
real(kind=wp) :: valuelp, valuelp1

!write(nf2,*) 'logic_g49b',logic_g50,logic_g49a,logic_g49b

ii = 1
if (logic_g50) then
  if (logic_g49b) then
    mm = iplplwei
    nn = iplprwei
    do i=1,ildownwei_segdd
      mm = mm+1
      nn = nn+1
      indexlp = index_lpext(ii)
      if (indexlp /= 0) then
        valuelp = value_lpext(ii)
        vector2(indexlp) = vector2(indexlp)+vector1(mm)*vector1(nn)*valuelp
      end if
      indexlp1 = index_lpext1(ii)
      if (indexlp1 /= 0) then
        valuelp1 = value_lpext1(ii)
        vector2(indexlp1) = vector2(indexlp1)+vector1(mm)*vector1(nn)*valuelp1
      end if
      ii = ii+1
    end do
  end if

  ii = ii+int_dd_drl
  mm0 = iplplwei
  nn = iplprwei+1
  do icle=1,2
    do j=2,ildownwei_segdd
      nn = nn+1
      mm = mm0
      do i=1,j-1
        mm = mm+1
        indexlp = index_lpext(ii)
        if (indexlp /= 0) then
          valuelp = value_lpext(ii)
          vector2(indexlp) = vector2(indexlp)+vector1(mm)*vector1(nn)*valuelp
        end if
        indexlp1 = index_lpext1(ii)
        if (indexlp1 /= 0) then
          valuelp1 = value_lpext1(ii)
          vector2(indexlp1) = vector2(indexlp1)+vector1(mm)*vector1(nn)*valuelp1
        end if
        ii = ii+1
      end do
    end do
    if (.not. logic_g49b) exit
    mm0 = iplprwei
    nn = iplplwei+1
  end do

else               !drl=.true.

  ii = ii+int_dd_drl
  if (logic_g49a) then
    mm0 = iplplwei
    nn = iplprwei
    ildownwei = ildownwei_segdd
    irdownwei = irdownwei_segdd
  else
    mm0 = iplprwei
    nn = iplplwei
    ildownwei = irdownwei_segdd
    irdownwei = ildownwei_segdd
  end if
  do j=1,irdownwei
    nn = nn+1
    mm = mm0
    do i=1,ildownwei
      mm = mm+1
      indexlp = index_lpext(ii)
      !if (indexlp /= 0) then
      valuelp = value_lpext(ii)
      vector2(indexlp) = vector2(indexlp)+vector1(mm)*vector1(nn)*valuelp
      !end if
      indexlp1 = index_lpext1(ii)
      !if (indexlp1 /= 0) then
      valuelp1 = value_lpext1(ii)
      vector2(indexlp1) = vector2(indexlp1)+vector1(mm)*vector1(nn)*valuelp1
      !end if
      ii = ii+1
    end do
  end do
end if

end subroutine inn_ext_dd_loop_unpack_g
