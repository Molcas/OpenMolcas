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
!           HIGH LEVEL WRITING SUBROUTINES
!----------------------------------------------------------------------!
!
! write_magnetic_moment
! write_electric_moment
! write_amfi
! write_angmom
! write_edipmom
! write_eigenv
! write_hso
! write_eso
! write_esfs
! write_nss
! write_nmult
! write_nroot
! write_iroot
! write_nstate
! write_szproj
! write_multiplicty
! write_gtens
! write_stev_cfp
! write_susc
! write_magn
!
!----------------------------------------------------------------------!

!----------------------------------------------------------------------!
!           HIGH LEVEL WRITING SUBROUTINE
!----------------------------------------------------------------------!

subroutine write_magnetic_moment(ANISO_FILE,n,moment,dbg)

use stdalloc, only: mma_allocate, mma_deallocate
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: ANISO_FILE, N
complex(kind=wp), intent(in) :: moment(3,N,N)
logical(kind=iwp), intent(in) :: dbg
real(kind=wp), allocatable :: ri(:,:), rr(:,:)

call mma_allocate(rr,n,n,label='rr')
call mma_allocate(ri,n,n,label='ri')
! projection X
rr(:,:) = real(moment(1,:,:))
ri(:,:) = aimag(moment(1,:,:))
call write_2d_real_array(ANISO_FILE,'$magn_xr',n,n,rr,dbg)
call write_2d_real_array(ANISO_FILE,'$magn_xi',n,n,ri,dbg)
! projection Y
rr(:,:) = real(moment(2,:,:))
ri(:,:) = aimag(moment(2,:,:))
call write_2d_real_array(ANISO_FILE,'$magn_yr',n,n,rr,dbg)
call write_2d_real_array(ANISO_FILE,'$magn_yi',n,n,ri,dbg)
! projection Z
rr(:,:) = real(moment(3,:,:))
ri(:,:) = aimag(moment(3,:,:))
call write_2d_real_array(ANISO_FILE,'$magn_zr',n,n,rr,dbg)
call write_2d_real_array(ANISO_FILE,'$magn_zi',n,n,ri,dbg)
call mma_deallocate(rr)
call mma_deallocate(ri)

end subroutine write_magnetic_moment
