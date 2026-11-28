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

subroutine orthog(kval,iiter,msta,idxvec)
!***********************************************************************
! on entry:
!   kval - dimension of current k space
! on out:
!   kval - dimension of new k space
!   iiter - iiter+1

use gugaci_global, only: indx, LuCiTv1, max_iter, mroot, nci_dim, vector1, vector2
use Constants, only: Zero
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(inout) :: kval, iiter
integer(kind=iwp), intent(in) :: msta, idxvec(max_iter)
integer(kind=iwp) :: jiter, jren, jrst, l, mt, mtidx, nd, nt, ntidx
real(kind=wp) :: vsum

do jiter=1,iiter
  if (jiter == 1) then
    jrst = 1
  else
    jrst = idxvec(jiter-1)+1
  end if
  jren = idxvec(jiter)
  nd = (jren-jrst+1)*nci_dim
  call read_ml(lucitv1,vector2,nd,jiter)
  do mt=msta,mroot
    mtidx = indx(mt-msta+1)
    do nt=jrst,jren
      ntidx = indx(nt-jrst+1)
      vsum = Zero
      do l=1,nci_dim
        vsum = vsum+vector1(mtidx+l)*vector2(ntidx+l)
      end do
      do l=1,nci_dim
        vector1(mtidx+l) = vector1(mtidx+l)-vsum*vector2(ntidx+l)
      end do
    end do
  end do
end do

! normalization of vector msta
vsum = Zero
call norm_a(nci_dim,vector1)
kval = kval+1

do mt=msta+1,mroot
  mtidx = indx(mt-msta+1)
  do nt=msta,mt
    ntidx = indx(nt-msta+1)
    vsum = Zero
    do l=1,nci_dim
      vsum = vsum+vector1(mtidx+l)*vector1(ntidx+l)
    end do
    do l=1,nci_dim
      vector1(mtidx+l) = vector1(mtidx+l)-vsum*vector1(ntidx+l)
    end do
  end do
  call norm_a(nci_dim,vector1(mtidx+1:mtidx+nci_dim))
  kval = kval+1
end do

iiter = iiter+1

!...end of orthog

end subroutine orthog
