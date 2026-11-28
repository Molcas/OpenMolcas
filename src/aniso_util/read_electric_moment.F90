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
!           HIGH LEVEL READING SUBROUTINE
!----------------------------------------------------------------------!

subroutine read_electric_moment(DATA_FILE,n,moment,dbg)

use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Zero, Ten, cZero
use Definitions, only: wp, iwp, u6

implicit none
integer(kind=iwp), intent(in) :: DATA_FILE, N
complex(kind=wp), intent(out) :: moment(3,N,N)
logical(kind=iwp), intent(in) :: dbg
integer(kind=iwp) :: i, j
real(kind=wp), allocatable :: ri(:,:), rr(:,:)
complex(kind=wp), allocatable :: M(:,:)
real(kind=wp), parameter :: MINIMAL_REAL = tiny(MINIMAL_REAL)*Ten
real(kind=wp), external :: dnrm2_, dznrm2_
logical(kind=iwp), external :: inquire_key_presence

moment(:,:,:) = cZero
call mma_allocate(rr,n,n,label='rr')
call mma_allocate(ri,n,n,label='ri')
! projection X
rr(:,:) = Zero
ri(:,:) = Zero
if (inquire_key_presence(DATA_FILE,'$edipm_xr')) call read_2d_real_array(DATA_FILE,'$edipm_xr',n,n,rr,dbg)
if (inquire_key_presence(DATA_FILE,'$edipm_xi')) call read_2d_real_array(DATA_FILE,'$edipm_xi',n,n,ri,dbg)
if (dbg) then
  write(u6,*) 'read_electric_moment::  norm of moment_xr=',dnrm2_(n*n,rr,1)
  write(u6,*) 'read_electric_moment::  norm of moment_xi=',dnrm2_(n*n,ri,1)
end if
moment(1,:,:) = cmplx(rr(:,:),ri(:,:),kind=wp)
if (dbg) then
  call mma_allocate(M,n,n,label='M')
  M(:,:) = moment(1,:,:)
  call check_hermiticity_matrix(n,M,dbg)
end if
! projection Y
rr(:,:) = Zero
ri(:,:) = Zero
if (inquire_key_presence(DATA_FILE,'$edipm_yr')) call read_2d_real_array(DATA_FILE,'$edipm_yr',n,n,rr,dbg)
if (inquire_key_presence(DATA_FILE,'$edipm_yi')) call read_2d_real_array(DATA_FILE,'$edipm_yi',n,n,ri,dbg)
if (dbg) then
  write(u6,*) 'read_electric_moment::  norm of moment_yr=',dnrm2_(n*n,rr,1)
  write(u6,*) 'read_electric_moment::  norm of moment_yi=',dnrm2_(n*n,ri,1)
end if
moment(2,:,:) = cmplx(rr(:,:),ri(:,:),kind=wp)
if (dbg) then
  M(:,:) = moment(2,:,:)
  call check_hermiticity_matrix(n,M,dbg)
end if
! projection Z
rr(:,:) = Zero
ri(:,:) = Zero
if (inquire_key_presence(DATA_FILE,'$edipm_zr')) call read_2d_real_array(DATA_FILE,'$edipm_zr',n,n,rr,dbg)
if (inquire_key_presence(DATA_FILE,'$edipm_zi')) call read_2d_real_array(DATA_FILE,'$edipm_zi',n,n,ri,dbg)
if (dbg) then
  write(u6,*) 'read_electric_moment::  norm of moment_zr=',dnrm2_(n*n,rr,1)
  write(u6,*) 'read_electric_moment::  norm of moment_zi=',dnrm2_(n*n,ri,1)
end if
moment(3,:,:) = cmplx(rr(:,:),ri(:,:),kind=wp)
if (dznrm2_(3*n*n,moment,1) <= MINIMAL_REAL) call WarningMessage(1,'read_electric_moment:: the norm of the read moment is zero!')
if (dbg) then
  M(:,:) = moment(3,:,:)
  call check_hermiticity_matrix(n,M,dbg)
  call mma_deallocate(M)
end if
call mma_deallocate(rr)
call mma_deallocate(ri)
if (dbg) then
  write(u6,*) 'read_electric_moment::  ELECTRIC MOMENT at the end of the suboutine'
  write(u6,*) 'projection X'
  do i=1,n
    write(u6,'(100(2F10.6,2x))') (moment(1,i,j),j=1,n)
  end do
  write(u6,*) 'projection Y'
  do i=1,n
    write(u6,'(100(2F10.6,2x))') (moment(2,i,j),j=1,n)
  end do
  write(u6,*) 'projection Z'
  do i=1,n
    write(u6,'(100(2F10.6,2x))') (moment(3,i,j),j=1,n)
  end do
end if

end subroutine read_electric_moment
