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

subroutine write_1d_real_array(LU,key,n,array,dbg)

use Constants, only: Ten
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: LU, n
character(len=*), intent(in) :: key
real(kind=wp), intent(in) :: array(n)
logical(kind=iwp), intent(in) :: dbg
integer(kind=iwp) :: i, ierr
character(len=500) :: line
real(kind=wp), parameter :: MINIMAL_REAL = tiny(MINIMAL_REAL)*Ten
character(len=*), parameter :: FMTI = '(20(I0,1x))', FMTR = '(5ES22.14)'
real(kind=wp), external :: dnrm2_

ierr = 0
if (n <= 0) then
  call WarningMessage(1,'write_1d_real_array:: nothing to write. Array size = 0.')
  return
end if
if (dnrm2_(n,array,1) <= MINIMAL_REAL) call WarningMessage(1,'write_1d_real_array:: all array elements are zero = 0.0')

rewind(LU)
call file_advance_to_string(LU,key,line,ierr,dbg)

if (ierr == 0) then
  ! if key is found, THEN rewrite the data
  write(LU,FMTI,iostat=ierr) n
  write(LU,FMTR,iostat=ierr) (array(i),i=1,n)
else if (ierr /= 0) then
  ! if the keyword is not found, THEN append the new keyword and data
  write(LU,'(A)',iostat=ierr)
  write(LU,'(A)',iostat=ierr) trim(key)
  if (ierr /= 0) call WarningMessage(1,'write_1d_real_array:: Something went wrong writing key'//trim(key))
  write(LU,FMTI,iostat=ierr) n
  write(LU,FMTR,iostat=ierr) (array(i),i=1,n)
  if (ierr /= 0) call WarningMessage(1,'write_1d_real_array:: Something went wrong writing data')
end if
write(LU,*,iostat=ierr)
call xFlush(LU)

end subroutine write_1d_real_array
