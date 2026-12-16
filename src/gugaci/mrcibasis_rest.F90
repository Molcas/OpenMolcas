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
! Copyright (C) 2007,2009, Bingbing Suo                                *
!***********************************************************************

subroutine mrcibasis_rest(ndim,mroot,mjn,indx,vb1,vb2,vcien,mth_eigen,ncivec)
!***********************************************************************
! this subroutine is revised by suo bing. the initial trial
! vectors are calculated.
! on entry:
!-----------------------------------------------------------------------
!     ndim  - dimension of ci space
!     mroot - number of roots are calculated
!     mjn
!     indx  - index of mth vector in vb1 vector
!     vb1   - vector1
!     vb2   - vector2
!
!  on out:
!-----------------------------------------------------------------------
!     vb1   - trial vectors

use gugaci_global, only: logic_inivec_read, LuCiDia, LuCiTv1, LuCiTv2, LuCiVec, max_kspace, max_root
use Constants, only: Zero, One
use Definitions, only: wp, iwp, u6

implicit none
integer(kind=iwp), intent(in) :: ndim, mroot, mjn(2*max_root), indx(max_kspace), mth_eigen, ncivec
real(kind=wp), intent(out) :: vb1(ncivec*ndim), vb2(ncivec*ndim)
real(kind=wp), intent(inout) :: vcien(mroot)
integer(kind=iwp) :: i, idx, ij, j, k, m, mjntm, nf23
real(kind=wp) :: sechc, vad, vsum

!write(u6,*) 'indx',indx(1:2*mroot)
!call read_ml(nf8,vb2,ndim,1)
call read_ml(lucidia,vb2,ndim,1)

i = mth_eigen
write(u6,'(2x,2i8,f18.8)') i,mjn(i),vb2(mjn(i)),mth_eigen

! initialize vb1-vector1 and th-vector2 to zero
vb1(1:ndim) = Zero
vb2(1:ndim) = Zero

j = mth_eigen
if (.not. logic_inivec_read) then
  ij = indx(1)
  vb1(ij+mjn(j)) = One
else
  call read_ml(nf23,vb1,ndim,j)
end if
!rewind(nf7)
do i=1,mth_eigen-1
  !read(nf7) vb2(1:ndim)
  call read_ml(lucivec,vb2,ndim,i)
  call orth_ab(ndim,vb1,vb2)
end do
call norm_a(ndim,vb1)

write(u6,'(2x,2i8,f18.8)') i,mjn(i),vb1(mjn(i))

call read_ml(lucidia,vb2,ndim,1)
!call read_ml(nf8,vb2,ndim,1)
!vcien(1) = vb2(mjn(j))
do i=1,ndim
  vb2(i) = vb1(i)*vb2(i)
end do

!write(u6,*) 'bbs debug 1'

call matrix_vector_multi_parallel_drt(sechc)
vsum = Zero
do i=1,ndim
  vsum = vsum+vb1(i)*vb2(i)
end do
vcien(1) = vsum

call write_ml(lucitv1,vb1,ndim,1)
call write_ml(lucitv2,vb2,ndim,1)

!write(u6,*) 'bbs debug 2'

vad = Zero
idx = 0
outer: do m=1,ndim
  do k=1,mth_eigen
    if (m == mjn(k)) cycle outer
  end do
  if (abs(vb2(m)) > vad) then
    vad = abs(vb2(m))
    idx = m
  end if
end do outer
mjntm = idx
!write(u6,*) 'mjn(kk)',idx,vb1(idx),vb2(idx)
!write(u6,*) 'bbs debug 3'

vb1(1:ndim) = Zero
vb2(1:ndim) = Zero

vb2(mjntm) = One
!rewind(nf7)
do i=1,mth_eigen-1
  !read(nf7) vb1(1:ndim)
  call read_ml(lucivec,vb1,ndim,i)
  call orth_ab(ndim,vb2,vb1)
end do
call read_ml(lucitv1,vb1,ndim,1)
call orth_ab(ndim,vb2,vb1)
call norm_a(ndim,vb2)
vb1(1:ndim) = vb2(1:ndim)

!write(u6,*) 'bbs debug 4'
call read_ml(lucidia,vb2,ndim,1)
!call read_ml(nf8,vb2,ndim,1)
do i=1,ndim
  vb2(i) = vb1(i)*vb2(i)
end do
!write(u6,*) 'bbs debug 5'

call matrix_vector_multi_parallel_drt(sechc)
call write_ml(lucitv1,vb1,ndim,2)
call write_ml(lucitv2,vb2,ndim,2)
!write(u6,*) ' initial vector 5'
!call abend()
!write(u6,*) 'bbs debug 6'

!...end of mrcibasis_rest

end subroutine mrcibasis_rest
