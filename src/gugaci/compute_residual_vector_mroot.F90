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

subroutine compute_residual_vector_mroot(mtsta,iiter,idxvec,vresid,vcien)
!***********************************************************************
! 2 mar 2007 - revised
! calculate residual vector
!      e|ck>-h|ck>
!      |ck>=\sigma(vu(i,m)*vector_i),i=1,j

use gugaci_global, only: indx, LuCiDia, LuCiTv1, LuCiTv2, max_kspace, max_root, mroot, nci_dim, vector1, vector2, vu
use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Zero
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: mtsta, iiter, idxvec(max_kspace)
real(kind=wp), intent(inout) :: vresid(max_root)
real(kind=wp), intent(in) :: vcien(max_root)
integer(kind=iwp) :: i, ij, irot, irte, irts, itidx, jiter, l, mt, mtidx, nd
real(kind=wp) :: depc, depcc, vtmp, vuim
real(kind=wp), allocatable :: diagelement(:)

depc = 1.0e-3_wp
nd = nci_dim*(mroot-mtsta+1)
vector1(1:nd) = Zero

do jiter=1,iiter
  if (jiter == 1) then
    irts = 1
  else
    irts = idxvec(jiter-1)+1
  end if
  irte = idxvec(jiter)
  nd = (irte-irts+1)*nci_dim
  call read_ml(lucitv1,vector2,nd,jiter)
  do mt=mtsta,mroot
    mtidx = indx(mt-mtsta+1)
    do irot=irts,irte
      vuim = vu(irot,mt)
      itidx = indx(irot-irts+1)
      do l=1,nci_dim
        vector1(mtidx+l) = vector1(mtidx+l)+vuim*vector2(itidx+l)
      end do
    end do
  end do
end do

! present ci vector, second record in lucidia
nd = nci_dim*(mroot-mtsta+1)
call write_ml(lucidia,vector1,nd,2)

do mt=mtsta,mroot
  mtidx = indx(mt-mtsta+1)
  !venergy = vcien(mt)
  do l=1,nci_dim
    !vector1(mtidx+l) = venergy*vector1(mtidx+l)
    vector1(mtidx+l) = Zero
  end do
end do

do jiter=1,iiter
  if (jiter == 1) then
    irts = 1
  else
    irts = idxvec(jiter-1)+1
  end if
  irte = idxvec(jiter)
  nd = (irte-irts+1)*nci_dim
  call read_ml(lucitv2,vector2,nd,jiter)
  do mt=mtsta,mroot
    mtidx = indx(mt-mtsta+1)
    do irot=irts,irte
      itidx = indx(irot-irts+1)
      vuim = vu(irot,mt)
      do l=1,nci_dim
        vector1(mtidx+l) = vector1(mtidx+l)+vuim*vector2(itidx+l)
      end do
    end do
  end do
end do

call mma_allocate(diagelement,nci_dim,label='diagelement')
call read_ml(lucidia,diagelement,nci_dim,1)
call read_ml(lucidia,vector2,nd,2)

! new approximation vector
ij = 0
do mt=mtsta,mroot
  mtidx = indx(mt-mtsta+1)
  vtmp = Zero
  do i=1,nci_dim
    depcc = vcien(mt)-diagelement(i)
    if (abs(depcc) < depc) depcc = depc
    vector1(mtidx+i) = (vector1(mtidx+i)-vector2(ij+i)*vcien(mt))/depcc
    vtmp = vtmp+vector1(ij+i)*vector1(ij+i)
  end do
  vresid(mt) = vtmp
  ij = ij+nci_dim
end do

call mma_deallocate(diagelement)

!...end of compute_residule_vector

end subroutine compute_residual_vector_mroot
