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

subroutine calprop(ngsm,nsbas,mroot,istate,jstate,nsi,npro,pname,ipcom,ptyp,aden,lmo,vprop,pgauge,pnuc,icall)

use OneDat, only: sOpSiz
use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Zero, One
use Definitions, only: wp, iwp, u6

#include "intent.fh"

implicit none
integer(kind=iwp), intent(in) :: ngsm, nsbas(ngsm), mroot, istate, jstate, nsi, npro, lmo
character(len=8), intent(_IN_) :: pname(npro), ptyp(npro)
integer(kind=iwp), intent(_IN_) :: ipcom(npro)
real(kind=wp), intent(in) :: aden(lmo)
real(kind=wp), intent(inout) :: vprop(mroot,mroot,npro), pgauge(3,npro), pnuc(npro)
integer(kind=iwp), intent(inout) :: icall
integer(kind=iwp) :: i, idummy(1), im, iopt, irtc, isymlb, j, nc, nc0, nc1, nsiz
real(kind=wp) :: sgn, val
real(kind=wp), allocatable :: amat(:), pint(:), smat(:)
real(kind=wp), external :: ddot_

! we have two kind of density matrix, symm or anti-symm
! compress density matrix
nc0 = 0
nc1 = 1
nc = 0
call mma_allocate(smat,nsi,label='smat')
call mma_allocate(amat,nsi,label='amat')
do im=1,ngsm
  if (nsbas(im) == 0) cycle
  do i=1,nsbas(im)
    do j=1,i-1
      smat(nc1) = aden(nc0+(j-1)*nsbas(im)+i)+aden(nc0+(i-1)*nsbas(im)+j)
      amat(nc1) = aden(nc0+(j-1)*nsbas(im)+i)-aden(nc0+(i-1)*nsbas(im)+j)
      !smat(nc1) = aden(nc+i,nc+j)+aden(nc+j,nc+i)
      !amat(nc1) = aden(nc+i,nc+j)-aden(nc+j,nc+i)
      nc1 = nc1+1
    end do
    smat(nc1) = aden(nc0+(i-1)*nsbas(im)+i)
    !smat(nc1) = aden(nc+i,nc+i)
    amat(nc1) = Zero
    nc1 = nc1+1
  end do
  nc = nc+nsbas(im)
  nc0 = nc0+nsbas(im)**2
end do

!open(100,file='dat1')
!do i=1,1293
!  write(100,'(i8,1x,f14.8)') i,smat(i)
!end do
!close(100)

nsiz = nsi
! read property int and calculated property
call mma_allocate(pint,nsiz+4,label='pint')
iopt = 0
do i=1,npro
  call irdone(irtc,ibset(iopt,sOpSiz),pname(i),ipcom(i),idummy,isymlb)
  if (irtc == 0) nsiz = idummy(1)
  call rdone(irtc,iopt,pname(i),ipcom(i),pint,isymlb)
  !write(u6,*) 'nsiz',nsiz
  if (icall == 0) then
    pgauge(1,i) = pint(nsiz+1)
    pgauge(2,i) = pint(nsiz+2)
    pgauge(3,i) = pint(nsiz+3)
    pnuc(i) = pint(nsiz+4)
  end if
  if (isymlb /= 1) then
    write(u6,*) 'error calcualte property,need debug'
    call abend()
  end if
  !write(u6,*) 'pop int'
  !write(u6,'(10(1x,f8.5))') pint(1:100)
  !write(u6,*) 'sden '
  !write(u6,'(10(1x,f8.5))') smat(1:100)

  ! calculate and save property
  sgn = One
  if (pname(i)(1:5) == 'MLTPL') sgn = -One
  if (ptyp(i)(1:4) == 'HERM') then
    val = sgn*ddot_(nsiz,smat,1,pint,1)
    vprop(istate,jstate,i) = val
    vprop(jstate,istate,i) = val
  else
    val = sgn*ddot_(nsiz,amat,1,pint,1)
    vprop(istate,jstate,i) = val
    vprop(jstate,istate,i) = -val
  end if
  !write(u6,*) nsiz,'val=',val
end do
call mma_deallocate(pint)
call mma_deallocate(smat)
call mma_deallocate(amat)

icall = 1

end subroutine calprop
