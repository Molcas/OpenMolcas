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

subroutine ajphy(jp,in_,jpihy)

use gugaci_global, only: iy, jj, jj_sub, jpad, kk, max_node, max_wei, no, norb_dz
use stdalloc, only: mma_allocate, mma_deallocate
use Definitions, only: iwp

implicit none
integer(kind=iwp), intent(in) :: jp
integer(kind=iwp), intent(inout) :: in_, jpihy(max_wei)
integer(kind=iwp) :: i, idr, j, jpe, jpn, jy, l, lr, nn
integer(kind=iwp), allocatable :: iin(:)

if (jp == jpad) then
  in_ = 1
  jpihy(1) = 0
  return
end if
call mma_allocate(iin,[0,max_node],label='iin')
iin(0) = 0
lr = kk(jp)
!write(u6,*) '  ajphy,jp,start,end',jp,no(nst-lr)+1,no(nst-lr+1)
jpe = no(lr+1)
iin(jpad:jpe) = 0
iin(jp) = 1
do jpn=no(lr-1),jpad,-1
  iin(jpn) = iin(jj_sub(1,jpn))+iin(jj_sub(2,jpn))+iin(jj_sub(3,jpn))+iin(jj_sub(4,jpn))
end do
in_ = iin(jpad)
idr = 0
do l=1,in_
  jpihy(l) = 0
  jy = l
  nn = jpad
  do i=norb_dz+1,lr-1
    do j=1,4
      if (jj(j,nn) == 0) cycle
      if (jy <= iin(jj_sub(j,nn))) then
        idr = j
        exit
      end if
      jy = jy-iin(jj_sub(j,nn))
    end do
    if (idr /= 1) jpihy(l) = jpihy(l)+iy(idr,nn)
    nn = jj_sub(idr,nn)
  end do
end do
call mma_deallocate(iin)

end subroutine ajphy
