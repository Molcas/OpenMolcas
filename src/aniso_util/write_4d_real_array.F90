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

subroutine write_4d_real_array(LU,key,n1,n2,n3,n4,array,dbg)

use Constants, only: Ten
use Definitions, only: wp, iwp, u6

implicit none
integer(kind=iwp), intent(in) :: LU, n1, n2, n3, n4
character(len=*), intent(in) :: key
real(kind=wp), intent(in) :: array(n1,n2,n3,n4)
logical(kind=iwp), intent(in) :: dbg
integer(kind=iwp) :: i, ierr, j, k, l
character(len=500) :: line
real(kind=wp), parameter :: MINIMAL_REAL = tiny(MINIMAL_REAL)*Ten
character(len=*), parameter :: FMTI = '(20(I0,1x))', FMTR = '(5ES22.14)'
real(kind=wp), external :: dnrm2_

ierr = 0
if ((n1 <= 0) .or. (n2 <= 0) .or. (n3 <= 0) .or. (n4 <= 0)) then
  call WarningMessage(1,'write_4d_real_array:: nothing to write. Array size = 0.')
  return
end if
if (dnrm2_(n1*n2*n3*n4,array,1) <= MINIMAL_REAL) call WarningMessage(1,'write_4d_real_array:: all array elements are zero = 0.')

rewind(LU)
call file_advance_to_string(LU,key,line,ierr,dbg)

if (ierr == 0) then
  ! if key is found, THEN rewrite the data
  write(LU,FMTI,iostat=ierr) n1,n2,n3,n4
  do i=1,n1
    do j=1,n2
      do k=1,n3
        write(LU,FMTR,iostat=ierr) (array(i,j,k,l),l=1,n4)
        if (ierr /= 0) call WarningMessage(2,'write_4d_real_array:: Something went wrong reading the array.')
        if (dbg) write(u6,*) 'write_4d_real_array::  i,j,k =',i,j,k
      end do
    end do
  end do
else if (ierr /= 0) then
  ! if the keyword is not found, THEN append the new keyword and data
  write(LU,'(A)',iostat=ierr)
  write(LU,'(A)',iostat=ierr) trim(key)
  if (ierr /= 0) call WarningMessage(1,'write_4d_real_array:: Something went wrong writing key'//trim(key))
  write(LU,FMTI,iostat=ierr) n1,n2,n3,n4
  do i=1,n1
    do j=1,n2
      do k=1,n3
        write(LU,FMTR,iostat=ierr) (array(i,j,k,l),l=1,n4)
        if (ierr /= 0) call WarningMessage(2,'write_4d_real_array:: Something went wrong writting the array.')
        if (dbg) write(u6,*) 'write_4d_real_array::  i,j,k =',i,j,k
      end do
    end do
  end do
end if
write(LU,*,iostat=ierr)
call xFlush(LU)

end subroutine write_4d_real_array
