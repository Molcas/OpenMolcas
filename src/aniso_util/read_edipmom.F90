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

subroutine read_edipmom(DATA_FILE,n,moment,dbg)

use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Zero, Ten
use Definitions, only: wp, iwp, u6

implicit none
integer(kind=iwp), intent(in) :: DATA_FILE, N
real(kind=wp), intent(out) :: moment(3,N,N)
logical(kind=iwp), intent(in) :: dbg
real(kind=wp), allocatable :: rr(:,:)
real(kind=wp), parameter :: MINIMAL_REAL = tiny(MINIMAL_REAL)*Ten
real(kind=wp), external :: dnrm2_
logical(kind=iwp), external :: inquire_key_presence

moment(:,:,:) = Zero
call mma_allocate(rr,n,n,label='rr')
! projection X
rr(:,:) = Zero
if (inquire_key_presence(DATA_FILE,'$edmom_x')) call read_2d_real_array(DATA_FILE,'$edmom_x',n,n,rr,dbg)
if (dbg) write(u6,*) 'read_edipmom::  norm of moment_x=',dnrm2_(n*n,rr,1)
moment(1,:,:) = rr(:,:)
! projection Y
rr(:,:) = Zero
if (inquire_key_presence(DATA_FILE,'$edmom_y')) call read_2d_real_array(DATA_FILE,'$edmom_y',n,n,rr,dbg)
if (dbg) write(u6,*) 'read_edipmom::  norm of moment_y=',dnrm2_(n*n,rr,1)
moment(2,:,:) = rr(:,:)
! projection Z
rr(:,:) = Zero
if (inquire_key_presence(DATA_FILE,'$edmom_z')) call read_2d_real_array(DATA_FILE,'$edmom_z',n,n,rr,dbg)
if (dbg) write(u6,*) 'read_edipmom::  norm of moment_z=',dnrm2_(n*n,rr,1)
moment(3,:,:) = rr(:,:)
call mma_deallocate(rr)
if (dnrm2_(3*n*n,moment,1) <= MINIMAL_REAL) call WarningMessage(1,'read_edipmom:: the norm of the read moment is zero!')

end subroutine read_edipmom
