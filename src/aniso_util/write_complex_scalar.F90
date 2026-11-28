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

subroutine write_complex_scalar(LU,key,c,dbg)

use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: LU
character(len=*), intent(in) :: key
complex(kind=wp), intent(in) :: c
logical(kind=iwp), intent(in) :: dbg
integer(kind=iwp) :: ierr
character(len=500) :: line
character(len=*), parameter :: FMTC = '(3(2ES22.14))'

ierr = 0
rewind(LU)
call file_advance_to_string(LU,key,line,ierr,dbg)
if (ierr == 0) then
  ! if key is found, THEN rewrite the data
  write(LU,FMTC,iostat=ierr) c
else if (ierr /= 0) then
  ! if the keyword is not found, THEN append the new keyword and data
  write(LU,'(A)',iostat=ierr)
  write(LU,'(A)',iostat=ierr) trim(key)
  if (ierr /= 0) call WarningMessage(1,'write_complex_scalar:: Something went wrong writing key'//trim(key))
  write(LU,FMTC,iostat=ierr) c
  if (ierr /= 0) call WarningMessage(1,'write_complex_scalar:: Something went wrong writing data')
end if
write(LU,*,iostat=ierr)
call xFlush(LU)

end subroutine write_complex_scalar
