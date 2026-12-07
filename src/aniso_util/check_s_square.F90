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

subroutine check_S_square(n,moment,dbg)
! valid also for J, L, S

use BLAS_wrappers, only: zgemm_
use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Quart, cZero, cOne
use Definitions, only: wp, iwp, u6

implicit none
integer(kind=iwp), intent(in) :: n
complex(kind=wp), intent(in) :: moment(3,n,n)
logical(kind=iwp), intent(in) :: dbg
integer(kind=iwp) :: i
real(kind=wp) :: S2_theoretic
complex(kind=wp) :: tr
complex(kind=wp), allocatable :: M(:,:), S2(:,:), X2(:,:), Y2(:,:), Z2(:,:)

call mma_allocate(X2,n,n,label='X2')
call mma_allocate(Y2,n,n,label='Y2')
call mma_allocate(Z2,n,n,label='Z2')
call mma_allocate(M,n,n,label='M')

M(:,:) = moment(1,:,:)
call zgemm_('c','n',n,n,n,cOne,M,n,M,n,cZero,X2,n)

M(:,:) = moment(2,:,:)
call zgemm_('c','n',n,n,n,cOne,M,n,M,n,cZero,Y2,n)

M(:,:) = moment(3,:,:)
call zgemm_('c','n',n,n,n,cOne,M,n,M,n,cZero,Z2,n)

call mma_deallocate(M)
call mma_allocate(S2,n,n,label='S2')

! matrix add:
! S2 = X2 + Y2 + Z2
S2(:,:) = X2(:,:)+Y2(:,:)+Z2(:,:)

tr = cZero
do i=1,n
  tr = tr+S2(i,i)
end do

S2_theoretic = real(n**3-n,kind=wp)*Quart

if (dbg) write(u6,'(A,ES22.14)') 'check_S_square::  trace of S2=(Sx).Sx+(Sy).Sy+(Sz).Sz = ',abs(tr)
if ((abs(tr)-S2_theoretic) > 1.0e-6_wp) then
  call WarningMessage(1,'check_S_square:: tr(S^2) - S2_theoretic is larger than 1.0e-6. The input moment looks inacurate')
else
  write(u6,'(A,ES22.14)') 'check_S_square:  The input moment passes the S^2 test.'
end if
call mma_deallocate(X2)
call mma_deallocate(Y2)
call mma_deallocate(Z2)
call mma_deallocate(S2)

end subroutine check_S_square
