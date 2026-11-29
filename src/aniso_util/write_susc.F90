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

subroutine write_susc(ANISO_FILE,s,n,field,zj,t,z,x,x_tens,dbg)
! n     :  number of temperature points
! field :  applied field
! zJ    :  intermolecular interaction
! t     :  temperature points
! z     :  partition function
! x     :  susceptibility X
! x_tens:  susceptibility tensor X_tens

use Constants, only: Ten
use Definitions, only: wp, iwp, u6

implicit none
integer(kind=iwp), intent(in) :: ANISO_FILE, n
character(len=*), intent(in) :: s
real(kind=wp), intent(in) :: field, zJ, t(n), z(n), x(n), x_tens(n,3,3)
logical(kind=iwp), intent(in) :: dbg
integer(kind=iwp) :: i, ierr, j, k
character(len=500) :: line
real(kind=wp), parameter :: MINIMAL_REAL = tiny(MINIMAL_REAL)*Ten
character(len=*), parameter :: FMTI = '(20(I0,1x))', FMTR = '(5ES22.14)'
real(kind=wp), external :: dnrm2_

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
!  call WarningMessage(1,'write_susc '//trim(s)//' :: the parameter s='//trim(s)// &
!                      ' is not understood. RETURN without write of X data.')
!  return
!end if

ierr = 0
if ((n <= 0)) then
  call WarningMessage(1,'write_susc '//trim(s)//' :: nothing to write. Array size = 0.')
  return
end if
if (dnrm2_(n,T,1) <= MINIMAL_REAL) call WarningMessage(1,'write_susc '//trim(s)//' :: all array T elements are zero = 0.')
if (dnrm2_(n,X,1) <= MINIMAL_REAL) call WarningMessage(1,'write_susc '//trim(s)//' :: all array X elements are zero = 0.')
if (dnrm2_(n,Z,1) <= MINIMAL_REAL) call WarningMessage(1,'write_susc '//trim(s)//' :: all array Z elements are zero = 0.')
if (dnrm2_(3*3*n,X_tens,1) <= MINIMAL_REAL) call WarningMessage(1,'write_susc '//trim(s)// &
                                                                ' :: all array X_tens elements are zero = 0.')

rewind(ANISO_FILE)
call file_advance_to_string(ANISO_FILE,'$susceptibility_'//trim(s),line,ierr,dbg)

if (ierr /= 0) then
  write(ANISO_FILE,'(A)',iostat=ierr)
  write(ANISO_FILE,'(A)',iostat=ierr) '$susceptibility_'//trim(s)
end if

write(ANISO_FILE,FMTI,iostat=ierr) n
write(ANISO_FILE,FMTR,iostat=ierr) zj,field
if (ierr /= 0) call WarningMessage(2,'write_susc '//trim(s)//' :: Something went wrong writing the zJ and field values.')
write(ANISO_FILE,FMTR,iostat=ierr) (T(i),i=1,n)
if (ierr /= 0) call WarningMessage(2,'write_susc '//trim(s)//' :: Something went wrong writing the T array.')
write(ANISO_FILE,FMTR,iostat=ierr) (Z(i),i=1,n)
if (ierr /= 0) call WarningMessage(2,'write_susc '//trim(s)//' :: Something went wrong writing the Z array.')
write(ANISO_FILE,FMTR,iostat=ierr) (X(i),i=1,n)
if (ierr /= 0) call WarningMessage(2,'write_susc '//trim(s)//' :: Something went wrong writing the X array.')
call xFlush(ANISO_FILE)
do j=1,3
  do k=1,3
    write(ANISO_FILE,FMTR,iostat=ierr) (X_tens(i,j,k),i=1,n)
    if (ierr /= 0) call WarningMessage(2,'write_susc '//trim(s)//' :: Something went wrong writing the X_tens array.')
  end do
end do
write(ANISO_FILE,*,iostat=ierr)
call xFlush(ANISO_FILE)
if (dbg) call xFlush(u6)

end subroutine write_susc
