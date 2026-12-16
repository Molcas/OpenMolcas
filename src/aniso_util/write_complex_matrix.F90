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
!           LOW LEVEL WRITING SUBROUTINE
!----------------------------------------------------------------------!

subroutine write_complex_matrix(LU,key,n,matrix,dbg)

use stdalloc, only: mma_allocate, mma_deallocate
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: LU, N
character(len=*), intent(in) :: key
complex(kind=wp), intent(in) :: matrix(N,N)
logical(kind=iwp), intent(in) :: dbg
real(kind=wp), allocatable :: ri(:,:), rr(:,:)

call mma_allocate(rr,n,n,label='rr')
call mma_allocate(ri,n,n,label='ri')
rr(:,:) = real(matrix(:,:))
ri(:,:) = aimag(matrix(:,:))
call write_2d_real_array(LU,key//'r',n,n,rr,dbg)
call write_2d_real_array(LU,key//'i',n,n,ri,dbg)
call mma_deallocate(rr)
call mma_deallocate(ri)

end subroutine write_complex_matrix
