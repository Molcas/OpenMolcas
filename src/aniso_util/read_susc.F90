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

subroutine read_susc(DATA_FILE,s,n,field,zj,t,x,x_tens,dbg)
! n     : number of temperature points
! zj    : intermolecular interaction
! field : applied field
! t     : temperature points
! x     : susceptibility X
! x_tens: susceptibility tensor, X_tens

use Constants, only: Zero, Ten
use Definitions, only: wp, iwp, u6

implicit none
integer(kind=iwp), intent(in) :: DATA_FILE
integer(kind=iwp), intent(inout) :: n
character(len=*), intent(in) :: s
real(kind=wp), intent(out) :: field, zj, t(n), x(n), x_tens(n,3,3)
logical(kind=iwp), intent(in) :: dbg
integer(kind=iwp) :: i, ierr, j, k
character(len=500) :: line
real(kind=wp), parameter :: MINIMAL_REAL = tiny(MINIMAL_REAL)*Ten
real(kind=wp), external :: dnrm2_

t(:) = Zero
x(:) = Zero
x_tens(:,:,:) = Zero
! s takes the values:
! 'x'
! 'x_field'
! 'x_minus_one'
! 'x_field_minus_one'
! 'xt'
! 'xt_field'
! 'xt_minus_one'
! 'xt_field_minus_one'
! 'x_zj'
! 'x_field_zj'
! 'x_minus_one_zj'
! 'x_field_minus_one_zj'
! 'xt_zj'
! 'xt_field_zj'
! 'xt_minus_one_zj'
! 'xt_field_minus_one_zj'
!if ((trim(s) /= 'x')                    .or. &
!    (trim(s) /= 'x_field')              .or. &
!    (trim(s) /= 'x_minus_one')          .or. &
!    (trim(s) /= 'x_field_minus_one')    .or. &
!    (trim(s) /= 'xt')                   .or. &
!    (trim(s) /= 'xt_field')             .or. &
!    (trim(s) /= 'xt_minus_one')         .or. &
!    (trim(s) /= 'xt_field_minus_one')   .or. &
!    (trim(s) /= 'x_zj')                 .or. &
!    (trim(s) /= 'x_field_zj')           .or. &
!    (trim(s) /= 'x_minus_one_zj')       .or. &
!    (trim(s) /= 'x_field_minus_one_zj') .or. &
!    (trim(s) /= 'xt_zj')                .or. &
!    (trim(s) /= 'xt_field_zj')          .or. &
!    (trim(s) /= 'xt_minus_one_zj')      .or. &
!    (trim(s) /= 'xt_field_minus_one_zj')) then
!
!  call WarningMessage(1,'read_x '//trim(s)//' :: the parameter s='//trim(s)//'is not understood. RETURN without read of X data.')
!  return
!end if

ierr = 0
if ((n <= 0)) then
  call WarningMessage(1,'read_x '//trim(s)//' :: nothing to read. Array size = 0.')
  return
end if

rewind(DATA_FILE)
call file_advance_to_string(DATA_FILE,'$susceptibility_'//trim(s),line,ierr,dbg)

! if key is found, THEN read the data
if (ierr == 0) then
  read(DATA_FILE,*,iostat=ierr) n
  read(DATA_FILE,*,iostat=ierr) zj,field
  if (ierr /= 0) call WarningMessage(2,'read_x '//trim(s)//' :: Something went wrong reading the zJ and field values.')
  read(DATA_FILE,*,iostat=ierr) (T(i),i=1,n)
  if (dnrm2_(n,T,1) < MINIMAL_REAL) call WarningMessage(1,'read_x '//trim(s)//' :: all array T elements are zero = 0.')
  if (ierr /= 0) call WarningMessage(2,'read_x '//trim(s)//' :: Something went wrong reading the T array.')
  read(DATA_FILE,*,iostat=ierr) (X(i),i=1,n)
  if (dnrm2_(n,X,1) < MINIMAL_REAL) call WarningMessage(1,'read_x '//trim(s)//' :: all array X elements are zero = 0.')
  if (ierr /= 0) call WarningMessage(2,'read_x '//trim(s)//' :: Something went wrong reading the X array.')
  do j=1,3
    do k=1,3
      read(DATA_FILE,*,iostat=ierr) (X_tens(i,j,k),i=1,n)
      if (ierr /= 0) call WarningMessage(2,'read_x '//trim(s)//' :: Something went wrong reading the X_tens array.')
    end do
  end do
  if (dnrm2_(n*3*3,X_tens,1) < MINIMAL_REAL) call WarningMessage(1,'read_x '//trim(s)//' :: all array X_tens elements are zero.')
  if (dbg) call xFlush(u6)
else
  write(u6,*) 'keyword $susceptibility_'//trim(s)//' was not found in DATA_FILE'
end if

end subroutine read_susc
