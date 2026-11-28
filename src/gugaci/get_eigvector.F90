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

subroutine get_eigvector(mtsta0,vcien,log_muliter)

use gugaci_global, only: cm_cri, ecih0, irfno, logic_mr, LuCiDia, LuCiVec, max_root, mroot, mth_eigen, nci_dim, ndim_h0, vector1, &
                         vector2
#ifdef _XIANEST_
use control, only: toptask
#endif
use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Zero, One
use Definitions, only: wp, iwp, u6

implicit none
integer(kind=iwp), intent(in) :: mtsta0
real(kind=wp), intent(in) :: vcien(max_root)
logical(kind=iwp), intent(in) :: log_muliter
integer(kind=iwp) :: i, j, jr, mt, nc, nd
real(kind=wp) :: de, dedav1, vcof
real(kind=wp), allocatable :: dav1(:), vcml(:) !, dav2(:), dav3(:), remei(:)

vector1(:) = Zero
nd = nci_dim*(mroot-mtsta0+1)
call read_ml(lucidia,vector2,nd,2)
if (log_muliter) then
  nc = 1
  do i=1,mtsta0-1
    !mtidx = indx(i)
    call read_ml(lucivec,vector1(nc:nc+nci_dim-1),nci_dim,i)
    nc = nc+nci_dim
  end do
  vector1(nc:nc+nd-1) = vector2(1:nd)

  ! write eigenvector into fort7
  nc = 1
  do i=1,mroot
    call write_ml(lucivec,vector1(nc:nc+nci_dim-1),nci_dim,i)
    nc = nc+nci_dim
  end do
  !write(u6,*) 'xxx cof'
  !write(u6,*) vector1(nci_dim+1:nci_dim+5)
  !call abend()
else
  call write_ml(lucivec,vector2,nci_dim,mth_eigen)
end if
!rewind(nf7)

call memcidiag_alloc()
call mma_allocate(dav1,max_root,label='dav1')
call mma_allocate(vcml,max_root,label='vcml')
!call mma_allocate(dav2,max_root,label='dav2')
!call mma_allocate(dav3,max_root,label='dav3')
!call mma_allocate(remei,max_root,label='remei')
do mt=1,mroot
  !*********************************************************************
  ! do davidson correction

  !if (.not. log_muliter) then
  call read_ml(lucivec,vector1,nci_dim,mt)
  !end if
  !mtidx = indx(mt)
  vcml(mt) = Zero
  do j=1,ndim_h0
    jr = j
    if (logic_mr) jr = irfno(j)
    vcml(mt) = vcml(mt)+vector1(jr)*vector1(jr)
  end do
  if (log_muliter) then
    de = ecih0(mt)-vcien(mt)
  else
    de = ecih0(mth_eigen)-vcien(mt)
  end if

  dedav1 = (One-vcml(mt))*de
  !dedav2=dedav1/(vcml(mt))
  !dedav3=dedav1/(2*vcml(mt)-1)
  !demei=dedav2*(n_electron*(n_electron-5)+6)/(n_electron*(n_electron-1))
  !demei=dedav2*(n_electron*(n_electron-5)+6)/(n_electron*(n_electron-1))
  dav1(mt) = vcien(mt)-dedav1
  !dav2(mt) = vcien(mt)-dedav2
  !dav3(mt) = vcien(mt)-dedav3
  !remei(mt) = vcien(mt)-demei

  write(u6,900)
  !write(u6,901) mt,vcien(mt),dav1(mt),dav2(mt),dav3(mt),remei(mt)
  !write(nf2,901) mt,vcien(mt),dav1(mt),dav2(mt),dav3(mt),remei(mt)
  write(u6,901) mt,vcien(mt),dav1(mt),vcml(mt)
  !read(nf7) vector2(1:nci_dim)
  write(u6,810) mt
  !mtidx = indx(mt)
  do i=1,nci_dim
    vcof = vector1(i)
    if (abs(vcof) > cm_cri) call found_a_config(i,vcof,2)
  end do
end do
call memcidiag_dealloc()
!call mma_deallocate(dev2)
!call mma_deallocate(dev3)
!call mma_deallocate(remei)

if (log_muliter) then
  write(u6,800)
  write(u6,900)
  do mt=1,mroot
    write(u6,901) mt,vcien(mt),dav1(mt),vcml(mt)
  end do
end if

#ifdef MOLPRO
if (toptask%task(8) == 1) then
  write(u6,*)
  write(u6,*) '++++++++  DATA CHECK +++++++++++++++++++++++++++++'
  call checkdata('r',mroot,8,0,vcien,'MRCI','ECI')
  call checkdata('r',mroot,8,0,dav1,'MRCI','ECI_DAV')
  write(u6,*) '++++++++++ END DATA CHECK ++++++++++++++++++++++++'
  write(u6,*)
end if
#else
call add_info('ECI',vcien,mroot,8)
call add_info('ECI_DAV',dav1,mroot,8)
#endif
call mma_deallocate(dav1)
call mma_deallocate(vcml)

800 format(/,1x,'mrsdci calculation converged')
810 format(/,1x,'the main references for root ',i3,/)
900 format(/1x,'nroot',6x,'ci energy',10x,'dav energy',8x,'coef')
901 format(1x,i3,2x,2(1x,f18.9),3x,f8.6)
!...end of get_eigvector

end subroutine get_eigvector
