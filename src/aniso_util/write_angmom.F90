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
!           HIGH LEVEL WRITING SUBROUTINE
!----------------------------------------------------------------------!

subroutine write_angmom(ANISO_FILE,n,moment,dbg)

use stdalloc, only: mma_allocate, mma_deallocate
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: ANISO_FILE, N
real(kind=wp), intent(in) :: moment(3,N,N)
logical(kind=iwp), intent(in) :: dbg
real(kind=wp), allocatable :: tmp(:,:)

call mma_allocate(tmp,N,N,label='tmp')
tmp(:,:) = moment(1,:,:)
call write_2d_real_array(ANISO_FILE,'$angmom_x',n,n,tmp,dbg)
tmp(:,:) = moment(2,:,:)
call write_2d_real_array(ANISO_FILE,'$angmom_y',n,n,tmp,dbg)
tmp(:,:) = moment(3,:,:)
call write_2d_real_array(ANISO_FILE,'$angmom_z',n,n,tmp,dbg)
call mma_deallocate(tmp)

end subroutine write_angmom
