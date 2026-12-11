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

subroutine matrmkmul(mtsta,iiter,idxvec,irset)
!***********************************************************************
! 27 feb 2007 - written by suo bing
! construct p matrix in b and h*b space
! on entry:
!   msta - start index of b space
!   mend - end index of b space
!   iiter - ith iteration

use Index_Functions, only: iTri, nTri_Elem
use gugaci_global, only: indx, LuCiTv1, LuCiTv2, max_iter, mroot, nci_dim, vector1, vector2, vp
use Constants, only: Zero
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: mtsta, iiter, idxvec(max_iter), irset
integer(kind=iwp) :: i, iidx, iit, ij, irot, jend, jidx, jre, jrot, jrs, l, mend, msta, nd, nroot
real(kind=wp) :: valsum, vsum

if ((iiter == 2) .and. (irset == 0)) then
  nroot = mroot-mtsta+1
  ! the first iteration
  call read_ml(lucitv1,vector1,nci_dim*mroot,1)
  call read_ml(lucitv2,vector2,nci_dim*mroot,1)
  do irot=1,mroot+nroot
    if (irot == mroot+1) call read_ml(lucitv1,vector1,nci_dim*mroot,2)
    ij = nTri_Elem(irot-1)
    if (irot <= mroot) then
      iidx = indx(irot)
    else
      iidx = indx(irot-mroot)
    end if
    jend = min(irot,mroot)
    do jrot=1,jend
      jidx = indx(jrot)
      valsum = Zero
      do i=1,nci_dim
        valsum = valsum+vector1(iidx+i)*vector2(jidx+i)
      end do
      vp(ij+jrot) = valsum
    end do
  end do
  call read_ml(lucitv2,vector2,nci_dim*mroot,2)
  do irot=mroot+1,mroot+nroot
    ij = nTri_Elem(irot-1)
    iidx = indx(irot-mroot)
    do jrot=mroot+1,irot
      jidx = indx(jrot-mroot)
      valsum = Zero
      do i=1,nci_dim
        valsum = valsum+vector1(iidx+i)*vector2(jidx+i)
      end do
      vp(ij+jrot) = valsum
    end do
  end do
else
  ! other iteration
  msta = idxvec(iiter-1)+1
  mend = idxvec(iiter)
  do iit=1,iiter
    if (iit == 1) then
      jrs = 1
    else
      jrs = idxvec(iit-1)+1
    end if
    jre = idxvec(iit)
    nd = (jre-jrs+1)*nci_dim
    call read_ml(lucitv2,vector2,nd,iit)
    do jrot=jrs,jre
      jidx = indx(jrot-jrs+1)
      do irot=msta,mend
        iidx = indx(irot-msta+1)
        vsum = Zero
        do l=1,nci_dim
          vsum = vsum+vector1(iidx+l)*vector2(jidx+l)
        end do
        vp(iTri(irot,jrot)) = vsum
      end do
    end do
  end do
end if

!write(u6,*) 'vp'
!do i=1,kval
!  nd = nTri_Elem(i-1)
!  write(u6,'(5(1x,f15.8))') vp(nd+1:nd+i)
!end do

!...end of matrmkmul

end subroutine matrmkmul
