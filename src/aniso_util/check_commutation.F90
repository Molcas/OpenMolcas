!************************************************************************
!* This file is part of OpenMolcas.                                     *
!*                                                                      *
!* OpenMolcas is free software; you can redistribute it and/or modify   *
!* it under the terms of the GNU Lesser General Public License, v. 2.1. *
!* OpenMolcas is distributed in the hope that it will be useful, but it *
!* is provided "as is" and without any express or implied warranties.   *
!* For more details see the full text of the license in the file        *
!* LICENSE or in <http://www.gnu.org/licenses/>.                        *
!************************************************************************

!----------------------------------------------------------------------!
!           HIGH LEVEL VERIFICATION SUBROUTINE
!----------------------------------------------------------------------!

subroutine check_commutation(n,moment,dbg)
! valid for S, L, J in spin-orbit basis

use BLAS_wrappers, only: zgemm_
use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: cZero, cOne, Onei
use Definitions, only: wp, iwp, u6

implicit none
integer(kind=iwp), intent(in) :: N
complex(kind=wp), intent(in) :: moment(3,N,N)
logical(kind=iwp), intent(in) :: dbg
integer(kind=iwp) :: i, j, l
complex(kind=wp) :: tr
complex(kind=wp), allocatable :: X(:,:), XY(:,:), XZ(:,:), Y(:,:), YX(:,:), YZ(:,:), Z(:,:), ZX(:,:), ZY(:,:)

! verify the commutation relations for S
call mma_allocate(X,n,n,label='X')
call mma_allocate(Y,n,n,label='Y')
call mma_allocate(Z,n,n,label='Z')
call mma_allocate(XY,n,n,label='XY')
call mma_allocate(YX,n,n,label='YX')
call mma_allocate(YZ,n,n,label='YZ')
call mma_allocate(ZY,n,n,label='ZY')
call mma_allocate(ZX,n,n,label='ZX')
call mma_allocate(XZ,n,n,label='XZ')

X(:,:) = moment(1,:,:)
Y(:,:) = moment(2,:,:)
Z(:,:) = moment(3,:,:)

call zgemm_('n','n',n,n,n,cOne,X,n,Y,n,cZero,XY,n)
call zgemm_('n','n',n,n,n,cOne,Y,n,X,n,cZero,YX,n)

call zgemm_('n','n',n,n,n,cOne,Y,n,Z,n,cZero,YZ,n)
call zgemm_('n','n',n,n,n,cOne,Z,n,Y,n,cZero,ZY,n)

call zgemm_('n','n',n,n,n,cOne,Z,n,X,n,cZero,ZX,n)
call zgemm_('n','n',n,n,n,cOne,X,n,Z,n,cZero,XZ,n)

if (dbg) then
  do l=1,3
    write(u6,'(A,I2)') 'check_commutation:: moment, projection, L=',l
    do i=1,n
      write(u6,'(10(2F8.4,2x))') (moment(l,i,j),j=1,n)
    end do
  end do

  write(u6,'(A,I2)') 'check_commutation:: XY-YX'
  do i=1,n
    write(u6,'(10(2F8.4,2x))') (XY(i,j)-YX(i,j),j=1,n)
  end do

  write(u6,'(A,I2)') 'check_commutation:: i*Z'
  do i=1,n
    write(u6,'(10(2F8.4,2x))') (Onei*moment(3,i,j),j=1,n)
  end do

  write(u6,'(A,I2)') 'check_commutation:: (XY-YX) -i*Z'
  do i=1,n
    write(u6,'(10(2F8.4,2x))') (XY(i,j)-YX(i,j)-Onei*moment(3,i,j),j=1,n)
  end do
end if

tr = cZero
do j=1,n
  do i=1,n
    tr = tr+XY(i,j)-YX(i,j)-Onei*moment(3,i,j)+YZ(i,j)-ZY(i,j)-Onei*moment(1,i,j)+ZX(i,j)-XZ(i,j)-Onei*moment(2,i,j)
  end do
end do

if (dbg) write(u6,'(A,ES22.14)') 'check_commutation::  trace of [Sx,Sy]-iSz = ',abs(tr)
if (abs(tr) > 1.0e-6_wp) then
  call WarningMessage(1,'check_commutation:: trace of [Sx,Sy]-iSz  is larger than 1.0e-6. The input moment looks inacurate')
else
  write(u6,'(A,ES22.14)') 'check_commutation:  The input moment passes all three commutation tests.'
end if

call mma_deallocate(X)
call mma_deallocate(Y)
call mma_deallocate(Z)
call mma_deallocate(XY)
call mma_deallocate(YX)
call mma_deallocate(YZ)
call mma_deallocate(ZY)
call mma_deallocate(ZX)
call mma_deallocate(XZ)

end subroutine check_commutation
