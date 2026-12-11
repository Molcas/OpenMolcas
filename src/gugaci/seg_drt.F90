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

subroutine seg_drt()

use gugaci_global, only: ihy, ipae, iy, jj, jj_sub, jpad, jpae, jphy, max_wei, ndim, no, nohy, norb_act, norb_dz, norb_inn
use stdalloc, only: mma_allocate, mma_deallocate
use Definitions, only: iwp

implicit none
integer(kind=iwp) :: i, ihypos, ij1, in_, iw, j(4), j1, j2, j3, j4, jde, jp, jp0, jpe, jpend, jpmax, jps, jpsta, lr
integer(kind=iwp), allocatable :: jpihy(:)

jpmax = no(norb_inn+1)
iy(:,:) = 0
ihy(:) = 0
jj_sub(:,:) = 0
jphy(:) = 0

iy(1,jpad) = 1
ndim = 0
if (norb_act == 0) then
  if (jpad /= ipae) return
  ndim = 1
  jj_sub(1,jpad) = jpae
  return
end if
do i=1,4
  j(i) = jj(i,jpad)
  if (j(i) /= 0) then
    iy(1,j(i)) = 1
    jj_sub(i,jpad) = j(i)
  end if
end do

jps = 1
jpe = no(norb_inn+1)
do jp=jps,jpe
  jj_sub(1:4,jp) = 0
  if (iy(1,jp) == 0) cycle
  do i=1,4
    j(i) = jj(i,jp)
    if (j(i) == 0) cycle
    iy(1,j(i)) = 1
    jj_sub(i,jp) = j(i)
  end do
end do

if (iy(1,jpae) == 0) then
  ndim = 0
  nohy = 0
  return
end if

iy(1,1:jpmax) = 0
iy(1,jpae) = 1

do jp0=no(norb_inn-1)+1,no(norb_inn)
  if (jj_sub(1,jp0) /= jpae) jj_sub(1,jp0) = 0
  if (jj_sub(2,jp0) /= jpae) jj_sub(2,jp0) = 0
  if (jj_sub(3,jp0) /= jpae) jj_sub(3,jp0) = 0
  if (jj_sub(4,jp0) /= jpae) jj_sub(4,jp0) = 0
end do
do lr=norb_inn-1,norb_dz+1,-1
  jps = no(lr)+1
  jpe = no(lr+1)
  do jde=jps,jpe
    j1 = jj_sub(1,jde)
    j2 = jj_sub(2,jde)
    j3 = jj_sub(3,jde)
    j4 = jj_sub(4,jde)
    iy(1,jde) = iy(1,j1)+iy(1,j2)+iy(1,j3)+iy(1,j4)
    if (iy(1,jde) /= 0) then
      if ((j2 /= 0) .and. (iy(1,j2) /= 0)) iy(2,jde) = iy(1,j1)
      if ((j3 /= 0) .and. (iy(1,j3) /= 0)) iy(3,jde) = iy(1,j1)+iy(1,j2)
      if ((j4 /= 0) .and. (iy(1,j4) /= 0)) iy(4,jde) = iy(1,jde)-iy(1,j4)
      !if (jde == 1) continue
    else
      do jp0=no(lr-1)+1,no(lr)
        if (jj_sub(1,jp0) == jde) jj_sub(1,jp0) = 0
        if (jj_sub(2,jp0) == jde) jj_sub(2,jp0) = 0
        if (jj_sub(3,jp0) == jde) jj_sub(3,jp0) = 0
        if (jj_sub(4,jp0) == jde) jj_sub(4,jp0) = 0
      end do
    end if
  end do
end do
lr = norb_dz+1
jde = jpad
j1 = jj_sub(1,jde)
j2 = jj_sub(2,jde)
j3 = jj_sub(3,jde)
j4 = jj_sub(4,jde)
iy(1,jde) = iy(1,j1)+iy(1,j2)+iy(1,j3)+iy(1,j4)
if (iy(1,jde) /= 0) then
  if ((j2 /= 0) .and. (iy(1,j2) /= 0)) iy(2,jde) = iy(1,j1)
  if ((j3 /= 0) .and. (iy(1,j3) /= 0)) iy(3,jde) = iy(1,j1)+iy(1,j2)
  if ((j4 /= 0) .and. (iy(1,j4) /= 0)) iy(4,jde) = iy(1,jde)-iy(1,j4)
  !if (jde == 1) continue
else
  do jp0=no(lr)+1,no(lr+1)
    if (jj_sub(1,jp0) == jde) jj_sub(1,jp0) = 0
    if (jj_sub(2,jp0) == jde) jj_sub(2,jp0) = 0
    if (jj_sub(3,jp0) == jde) jj_sub(3,jp0) = 0
    if (jj_sub(4,jp0) == jde) jj_sub(4,jp0) = 0
  end do
end if

ndim = iy(1,jpad)
!=======================================================================
jphy(jpad) = 1
ihy(1) = 1
ihy(2) = 0

ihypos = 3
do i=1,4
  j(i) = jj_sub(i,jpad)
  if (j(i) == 0) cycle
  iw = 0
  if (i /= 1) iw = iy(i,jpad)
  jphy(j(i)) = 1
  ihy(ihypos) = 1
  ihy(ihypos+1) = iw
  ihypos = ihypos+2
end do

call mma_allocate(jpihy,max_wei,label='jpihy')
lr = norb_dz+1
jpsta = no(lr)+1
jpend = jpae
do jp=jpsta,jpend
  if (iy(1,jp) == 0) cycle
  call ajphy(jp,in_,jpihy)
  jphy(jp) = ihypos
  ihy(ihypos) = in_
  do ij1=1,in_
    ihypos = ihypos+1
    ihy(ihypos) = jpihy(ij1)
  end do
  ihypos = ihypos+1
end do
nohy = ihypos-1
!write(u6,'(3x,4i10)') jpad,jpae,ndim,nohy
call mma_deallocate(jpihy)

end subroutine seg_drt
