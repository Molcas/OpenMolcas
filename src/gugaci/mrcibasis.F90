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

subroutine mrcibasis(ndim,mroot,mjn,indx,vb1,vb2,vcien,mth_eigen,ncivec)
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
!     mth_eigen - 0 or 1
!  on out:
!-----------------------------------------------------------------------
!     vb1   - trial vectors

use gugaci_global, only: logic_inivec_read, LuCiDia, LuCiTv1, LuCiTv2, max_kspace, max_root !, logic_tdav
use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Zero, One
use Definitions, only: wp, iwp, u6

implicit none
integer(kind=iwp), intent(in) :: ndim, mjn(2*max_root), mth_eigen, ncivec
integer(kind=iwp), intent(inout) :: mroot
integer(kind=iwp), intent(out) :: indx(max_kspace)
real(kind=wp), intent(out) :: vb1(ncivec*ndim), vb2(ncivec*ndim), vcien(mroot)
integer(kind=iwp) :: i, idx, ij, im, indx0, j, jdx, k, kk, l, m, nf23, numdim
real(kind=wp) :: sechc, vad, vsum
integer(kind=iwp), allocatable :: mjntmp(:)
real(kind=wp), allocatable :: vdia(:), vdiatmp(:)

call read_ml(lucidia,vb2,ndim,1)

!call read_ml(nf8,vb2,ndim,1)
indx(1:max_kspace) = 0
indx0 = 0
call mma_allocate(vdia,2*mroot,label='vdia')
do i=1,mroot
  indx(i) = indx0
  indx0 = indx0+ndim
  vdia(i) = vb2(mjn(i))
end do

do i=1,mroot
  write(u6,'(2x,2i8,f18.8)') i,mjn(i),vb2(mjn(i))
end do
call mma_allocate(mjntmp,2*mroot,label='mjntmp')
mjntmp(1:mroot) = mjn(1:mroot)

! initialize vb1-vector1 and th-vector2 to zero
if (mth_eigen == 0) then
  if (logic_inivec_read) then
    numdim = ndim*mroot
    do m=1,numdim
      vb1(m) = Zero
      vb2(m) = Zero
    end do
    call read_ml(nf23,vb1,numdim,1)
  else
    numdim = ndim*mroot
    vb1(1:numdim) = Zero
    vb2(1:numdim) = Zero
    do j=1,mroot
      ij = indx(j)
      vb1(ij+mjn(j)) = One
      vb2(ij+mjn(j)) = vdia(j)
      vcien(j) = vdia(j)
    end do
  end if
else
  if (logic_inivec_read) then
    vb1(1:ndim) = Zero
    vb2(1:ndim) = Zero
    call read_ml(nf23,vb1(1),ndim,mth_eigen)
  else
    vb1(1:ndim) = Zero
    vb2(1:ndim) = Zero
    j = mth_eigen
    ij = indx(1)
    vb1(ij+mjn(j)) = One
    vb2(ij+mjn(j)) = vdia(j)
    vcien(1) = vdia(j)
    mroot = 1
  end if
end if

!write(u6,*) ' initial basis vector 0',nf23

if (logic_inivec_read) then
  call read_ml(lucidia,vb2,ndim,1)
  !call read_ml(nf8,vb2,ndim,1)
  if (mth_eigen == 0) then
    do j=2,mroot
      idx = indx(j)
      do k=idx+1,idx+ndim
        vb2(k) = vb1(k)*vb2(k-idx)
      end do
    end do
    do k=1,ndim
      vb2(k) = vb1(k)*vb2(k)
    end do
  else
    do k=1,ndim
      vb2(k) = vb1(k)*vb2(k)
    end do
  end if
  !do i=1,100
  !  write(u6,'(2(f18.9,1x))') vb1(i),vb2(i)
  !end do
  !call abend()

  call matrix_vector_multi_parallel_drt(sechc)

  if (mth_eigen == 0) then
    do j=1,mroot
      vsum = Zero
      idx = indx(j)
      do k=idx+1,idx+ndim
        vsum = vsum+vb1(k)*vb2(k)
      end do
      vcien(j) = vsum
      write(u6,*) 'vcien(j)',vsum
    end do
  else
    vsum = Zero
    do k=1,ndim
      vsum = vsum+vb1(k)*vb2(k)
    end do
    vcien(1) = vsum
  end if
else
  call matrix_vector_multi_v(sechc)
end if
! write vector1 and vector2 to fort3 and fort4
call write_ml(lucitv1,vb1,ndim*mroot,1)
call write_ml(lucitv2,vb2,ndim*mroot,1)

call read_ml(lucidia,vb1,ndim,1)
!call read_ml(nf8,vb1,ndim,1)
call mma_allocate(vdiatmp,2*mroot,label='vdiatmp')
if (mth_eigen == 0) then
  do kk=mroot+1,2*mroot
    ij = indx(kk-mroot)
    vad = Zero
    idx = 0
    outer1: do m=1,ndim
      do l=1,kk-1
        if (m == mjntmp(l)) cycle outer1
      end do
      if (abs(vb2(m+ij)) > vad) then
        vad = abs(vb2(m+ij))
        idx = m
      end if
    end do outer1
    mjntmp(kk) = idx
    vdiatmp(kk) = vb1(idx)
    write(u6,*) 'mjn(kk)',idx,vb1(idx+ij),vb2(idx+ij)
  end do
else
  kk = 2
  ij = indx(kk-mroot)
  vad = Zero
  idx = 0
  l = mth_eigen
  outer2: do m=1,ndim
    do k=1,mth_eigen
      if (m == mjn(k)) cycle outer2
    end do
    if (abs(vb2(m)) > vad) then
      vad = abs(vb2(m))
      idx = m
    end if
  end do outer2
  mjntmp(kk) = idx
  vdiatmp(kk) = vb1(idx)
  write(u6,*) 'mjn(kk)',idx,vb1(idx),vb2(idx)
end if

numdim = ndim*mroot
vb1(1:numdim) = Zero
vb2(1:numdim) = Zero
!write(u6,*) ' initial vector 3',vdia(2),mroot
call mma_deallocate(vdia)

if (mth_eigen == 0) then
  do m=mroot+1,2*mroot
    im = indx(m-mroot)
    vb1(im+mjntmp(m)) = One
    vb2(im+mjntmp(m)) = vdiatmp(m)
  end do

  if (logic_inivec_read) then
    call read_ml(lucitv1,vb2,numdim,1)
    do i=mroot+1,2*mroot
      idx = indx(i-mroot)+1
      do j=1,mroot
        jdx = indx(j)+1
        call orth_ab(ndim,vb1(idx),vb2(jdx))
      end do
      do j=mroot+1,i-1
        jdx = indx(j-mroot)+1
        call orth_ab(ndim,vb1(idx),vb1(jdx))
      end do
      call norm_a(ndim,vb1(idx))
    end do
  end if
else
  vb1(mjntmp(2)) = One
  vb2(mjntmp(2)) = vdiatmp(2)

  if (logic_inivec_read) then
    call read_ml(lucitv1,vb2,ndim,mth_eigen)
    call orth_ab(ndim,vb1,vb2)
    call norm_a(ndim,vb1)
  end if
end if
call mma_deallocate(mjntmp)
call mma_deallocate(vdiatmp)

if (logic_inivec_read) then
  call read_ml(lucidia,vb2,ndim,1)

  !call read_ml(nf8,vb2,ndim,1)
  if (mth_eigen == 0) then
    do j=2,mroot
      idx = indx(j)
      do k=idx+1,idx+ndim
        vb2(k) = vb1(k)*vb2(k-idx)
      end do
    end do
    do k=1,ndim
      vb2(k) = vb1(k)*vb2(k)
    end do
  else
    do k=1,ndim
      vb2(k) = vb1(k)*vb2(k)
    end do
  end if

  !do i=1,100
  !  write(u6,'(2(f18.9,1x))') vb1(i),vb2(i)
  !end do
  !call abend()

  call matrix_vector_multi_parallel_drt(sechc)
else
  call matrix_vector_multi_parallel_drt(sechc)
end if

call write_ml(lucitv1,vb1,ndim*mroot,2)
call write_ml(lucitv2,vb2,ndim*mroot,2)

!...end of mrcibasis

end subroutine mrcibasis
