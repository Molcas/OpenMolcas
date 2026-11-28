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

subroutine read_spin_moment(DATA_FILE,n,moment,dbg)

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

if (dbg) write(u6,*) 'ENTER read_spin_moment'
moment(:,:,:) = cZero
call mma_allocate(rr,n,n,label='rr')
call mma_allocate(ri,n,n,label='ri')
! projection X
rr(:,:) = Zero
ri(:,:) = Zero
if (dbg) then
  write(u6,*) 'ENTER read_spin_moment p2  :spin_xr: ',inquire_key_presence(DATA_FILE,'$spin_xr')
  write(u6,*) 'ENTER read_spin_moment p2  :spin_xi: ',inquire_key_presence(DATA_FILE,'$spin_xi')
  write(u6,*) 'ENTER read_spin_moment p2  :spin_yr: ',inquire_key_presence(DATA_FILE,'$spin_yr')
  write(u6,*) 'ENTER read_spin_moment p2  :spin_yi: ',inquire_key_presence(DATA_FILE,'$spin_yi')
  write(u6,*) 'ENTER read_spin_moment p2  :spin_zr: ',inquire_key_presence(DATA_FILE,'$spin_zr')
  write(u6,*) 'ENTER read_spin_moment p2  :spin_zi: ',inquire_key_presence(DATA_FILE,'$spin_zi')
  call xFlush(u6)
end if
if (inquire_key_presence(DATA_FILE,'$spin_xr')) call read_2d_real_array(DATA_FILE,'$spin_xr',n,n,rr,dbg)
if (dbg) then
  write(u6,*) 'ENTER read_spin_moment p3'
  call xFlush(u6)
end if
if (inquire_key_presence(DATA_FILE,'$spin_xi')) call read_2d_real_array(DATA_FILE,'$spin_xi',n,n,ri,dbg)
if (dbg) then
  write(u6,*) 'ENTER read_spin_moment p4'
  write(u6,*) 'read_spin_moment::  norm of moment_zr=',dnrm2_(n*n,rr,1)
  write(u6,*) 'read_spin_moment::  norm of moment_zi=',dnrm2_(n*n,ri,1)
  write(u6,*) 'ENTER read_spin_moment p5'
  call xFlush(u6)
end if
moment(1,:,:) = cmplx(rr(:,:),ri(:,:),kind=wp)
if (dbg) then
  write(u6,*) 'ENTER read_spin_moment p6'
  call mma_allocate(M,n,n,label='M')
  M(:,:) = moment(1,:,:)
  call check_hermiticity_matrix(n,M,dbg)
  call xFlush(u6)
end if
! projection Y
rr(:,:) = Zero
ri(:,:) = Zero
if (inquire_key_presence(DATA_FILE,'$spin_yr')) call read_2d_real_array(DATA_FILE,'$spin_yr',n,n,rr,dbg)
if (inquire_key_presence(DATA_FILE,'$spin_yi')) call read_2d_real_array(DATA_FILE,'$spin_yi',n,n,ri,dbg)
if (dbg) then
  write(u6,*) 'read_spin_moment::  norm of moment_zr=',dnrm2_(n*n,rr,1)
  write(u6,*) 'read_spin_moment::  norm of moment_zi=',dnrm2_(n*n,ri,1)
  call xFlush(u6)
end if
moment(2,:,:) = cmplx(rr(:,:),ri(:,:),kind=wp)
if (dbg) then
  M(:,:) = moment(2,:,:)
  call check_hermiticity_matrix(n,M,dbg)
end if
! projection Z
rr(:,:) = Zero
ri(:,:) = Zero
if (inquire_key_presence(DATA_FILE,'$spin_zr')) call read_2d_real_array(DATA_FILE,'$spin_zr',n,n,rr,dbg)
if (inquire_key_presence(DATA_FILE,'$spin_zi')) call read_2d_real_array(DATA_FILE,'$spin_zi',n,n,ri,dbg)
if (dbg) then
  write(u6,*) 'read_spin_moment::  norm of moment_zr=',dnrm2_(n*n,rr,1)
  write(u6,*) 'read_spin_moment::  norm of moment_zi=',dnrm2_(n*n,ri,1)
  call xFlush(u6)
end if
moment(3,:,:) = cmplx(rr(:,:),ri(:,:),kind=wp)
if (dznrm2_(3*n*n,moment,1) <= MINIMAL_REAL) call WarningMessage(1,'read_spin:: the norm of the read moment is zero!')
if (dbg) then
  M(:,:) = moment(3,:,:)
  call check_hermiticity_matrix(n,M,dbg)
  call mma_deallocate(M)
end if
call mma_deallocate(rr)
call mma_deallocate(ri)
if (dbg) call check_commutation(n,moment,dbg)

if (dbg) then
  write(u6,*) 'read_spin_moment::  SPIN MOMENT at the end of the suboutine'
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
if (dbg) write(u6,*) 'EXIT read_spin_moment'

end subroutine read_spin_moment
