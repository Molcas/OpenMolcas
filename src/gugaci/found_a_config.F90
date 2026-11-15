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

! generate and print csfs

subroutine found_a_config(ndl,de,npr)

use gugaci_global, only: ipae, iseg_downwei, iw_downwei, iw_sta, jd, jpad, jpad_upwei, jpae, js, jt, jv, map_orb_order, mxnode, &
                         ndim, ndr, ng_sm, nlsm_frz, noidx, norb_act, norb_all, norb_dz, norb_ext, nu_ad, nu_ae, nwalk
use stdalloc, only: mma_allocate, mma_deallocate
use Definitions, only: wp, iwp, u6

implicit none
integer(kind=iwp), intent(in) :: ndl, npr
real(kind=wp), intent(in) :: de
integer(kind=iwp) :: i, im, iwupwei, j, jaedownwei, jpad_, l, ndimsum, ne, no_dz, noi, ns, nst
real(kind=wp) :: sqde
character(len=18) :: form1
integer(kind=iwp), allocatable :: norbindex(:), norbsymm(:), norbwalk(:), nwalk_gamess(:)

ndr = ndl
nst = norb_all
do l=1,norb_ext+norb_act
  nwalk(l) = 0
end do
no_dz = nst-norb_dz+1
do l=no_dz,nst
  nwalk(l) = 3
end do
ndimsum = 0
if ((npr == 1) .or. (npr == 0)) then
  jpae = jv
  ipae = 1
  jaedownwei = iseg_downwei(ipae)
  jpad = 1
  iw_sta(jpad,ipae) = ndimsum
  call seg_drt()                             !   jpad_upwei(*)        = jp
  iwupwei = jpad_upwei(jpad)                 !   iw_sta(jpad,jpae)
  iw_downwei(jpad,ipae) = ndim               !   iw_downwei(jpad,jpae)
  ndimsum = ndimsum+ndim*jaedownwei*iwupwei  !   iseg_dim(jpae)    =
  call config_act()                          !   jpae_upwei(jpae)  =
else

  jpae = jv
  ipae = 1
  jaedownwei = iseg_downwei(ipae)
  do jpad_=1,mxnode
    jpad = jpad_ ! jpad is in global module, is this necessary?
    iw_sta(jpad,ipae) = ndimsum
    if (nu_ad(jpad) == 0) cycle
    call seg_drt()                             !   jpad_upwei(*)        = jp
    iwupwei = jpad_upwei(jpad)                 !   iw_sta(jpad,jpae)
    iw_downwei(jpad,ipae) = ndim               !   iw_downwei(jpad,jpae)
    ndimsum = ndimsum+ndim*jaedownwei*iwupwei  !   iseg_dim(jpae)    =
    if (ndim == 0) cycle                       !   jpae_sta(jpae)    = jpa
    call config_act()                          !   jpae_upwei(jpae)  =
  end do
  do im=1,8
    jpae = jd(im)
    ipae = 1+im
    iw_sta(1:mxnode,ipae) = ndimsum
    if (nu_ae(ipae) == 0) cycle
    jaedownwei = iseg_downwei(ipae)
    do jpad_=1,mxnode
      jpad = jpad_ ! jpad is in global module, is this necessary?
      iw_sta(jpad,ipae) = ndimsum
      if (nu_ad(jpad) == 0) cycle
      call seg_drt()
      iwupwei = jpad_upwei(jpad)
      iw_downwei(jpad,ipae) = ndim
      ndimsum = ndimsum+ndim*jaedownwei*iwupwei
      if (ndim == 0) cycle
      call config_act()
    end do
  end do
  do im=1,8
    jpae = jt(im)
    ipae = 9+im
    iw_sta(1:mxnode,ipae) = ndimsum
    if (nu_ae(ipae) == 0) cycle
    jaedownwei = iseg_downwei(ipae)
    do jpad_=1,mxnode
      jpad = jpad_ ! jpad is in global module, is this necessary?
      iw_sta(jpad,ipae) = ndimsum
      if (nu_ad(jpad) == 0) cycle
      call seg_drt()
      iwupwei = jpad_upwei(jpad)
      iw_downwei(jpad,ipae) = ndim
      ndimsum = ndimsum+ndim*jaedownwei*iwupwei
      if (ndim == 0) cycle
      call config_act()
    end do
  end do
  do im=1,8
    jpae = js(im)
    ipae = 17+im
    if (nu_ae(ipae) == 0) cycle
    do jpad_=1,mxnode
      jpad = jpad_ ! jpad is in global module, is this necessary?
      if (nu_ad(jpad) == 0) cycle
      call seg_drt()
      if (ndim == 0) cycle
      call config_act()
    end do
  end do
  call config_dbl()
  call config_ext()

end if

if (npr == 0) return

call mma_allocate(norbindex,norb_all,label='norbindex')
call mma_allocate(norbsymm,norb_all,label='norbsymm')
call mma_allocate(norbwalk,norb_all,label='norbwalk')
call mma_allocate(nwalk_gamess,norb_all,label='nwalk_gamess')

nwalk_gamess(1:norb_all) = 0
do i=1,nst
  nwalk_gamess(i) = nwalk(nst-i+1)
end do
if (npr == 1) then
  write(u6,1000) ndr,de
else
  sqde = de*de
  write(u6,1001) ndr,de,sqde
end if

!if (intgen == 1) then
!  ! gamess integral
!  i = 0
!  j = 0
!  do i=norb_frz+1,nst
!    if (nwalk_gamess(map_orb_order(i)) > 0) then
!      j = j+1
!      norbindex(j) = i
!      norbsymm(j) = lsmorb(i)
!      norbwalk(j) = nwalk_gamess(map_orb_order(i))
!    end if
!  end do
!
!  !write(form1,2010) '(4x,i4,1x,',ng_sm,'(1x','i'
!  write(form1,1010) '(4x,a4,',j,'(1x,i3))'
!  write(u6,form1) 'norb',(norbindex(i),i=1,j)
!  write(u6,form1) 'sym ',(norbsymm(i),i=1,j)
!  write(u6,form1) 'walk',(norbwalk(i),i=1,j)
!else
i = 0
j = 0
do im=1,ng_sm
  ns = noidx(im)+nlsm_frz(im)+1
  if (im == ng_sm) then
    ne = norb_all
  else
    ne = noidx(im+1)
  end if
  do i=ns,ne
    if (nwalk_gamess(map_orb_order(i)) > 0) then
      j = j+1
      noi = i-noidx(im)
      norbindex(j) = noi
      norbsymm(j) = im
      norbwalk(j) = nwalk_gamess(map_orb_order(i))
    end if
  end do
end do

write(form1,1010) '(4x,a4,',j,'(1x,i3))'
write(u6,form1) 'norb',(norbindex(i),i=1,j)
write(u6,form1) 'sym ',(norbsymm(i),i=1,j)
write(u6,form1) 'walk',(norbwalk(i),i=1,j)
!end if
call mma_deallocate(norbindex)
call mma_deallocate(norbsymm)
call mma_deallocate(norbwalk)
call mma_deallocate(nwalk_gamess)

1000 format(/4x,'csf',i8,6x,'scf energy',f18.8,/)
1001 format(/4x,'csf',i8,2x,'coef',f10.6,2x,'weight',1x,f8.6/)
1010 format(a7,i3,a8)

end subroutine found_a_config
