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

subroutine formh0()

use Index_Functions, only: iTri, nTri_Elem
use gugaci_global, only: irf, irfno, lenvec, log_prod, logic_mr, max_vector, ndim_h0, vector1, vector2, vint_ci
use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Zero
use Definitions, only: wp, iwp, u6

implicit none
integer(kind=iwp) :: i, iconf1, iconf2, ii, iicc, ir1, ir2, mnh0, mnrh0, num
real(kind=wp), allocatable :: buff(:)

num = nTri_Elem(ndim_h0)
if (num > max_vector) then
  write(u6,*) ' not enough space to store h0 matrix',num
# ifndef MOLPRO
  call abend()
# endif
  !call abend()
end if

vector2(1:lenvec) = Zero
log_prod = 2
call readint(1,vint_ci)
! act complete loop
call cloop_in_act()
! dbl- act loop
call ploop_in_act()

! save the h0 matrix into sracth file 23 to use later
if (logic_mr) then ! rst
  call mma_allocate(buff,ndim_h0,label='buff')
  buff(1:ndim_h0) = vector1(1:ndim_h0)
  vector1(1:lenvec) = Zero
  mnh0 = nTri_Elem(ndim_h0)
  vector1(1:mnh0) = vector2(1:mnh0)
  mnrh0 = nTri_Elem(irf)
  vector2(1:mnrh0) = Zero
  do ir1=1,irf
    iconf1 = irfno(ir1)
    ii = nTri_Elem(ir1)
    vector2(ii) = buff(iconf1)
    ii = ii-ir1
    do ir2=1,ir1-1
      iconf2 = irfno(ir2)
      ii = ii+1
      iicc = iTri(iconf1,iconf2)
      vector2(ii) = vector1(iicc)
    end do
  end do
  ndim_h0 = irf
  call mma_deallocate(buff)
else
  do i=1,ndim_h0   ! rcas
    ii = nTri_Elem(i)
    vector2(ii) = vector2(ii)+vector1(i)
  end do
end if

!do i=1,ndim_h0
!  write(u6,'(i4,1x,f12.6)') i,vector1(i)
!end do
!call abend()
write(u6,'(a24,i5)') ' dimension of h0 space= ',ndim_h0
log_prod = 1

!open(100,file='h0_new')
!do i=1,num
!  write(100,*) i,vector2(i)
!end do
!close(100)
!call abend()

end subroutine formh0
