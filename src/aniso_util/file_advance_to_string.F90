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
!           BASIC FILE SUBROUTINE
!----------------------------------------------------------------------!

subroutine file_advance_to_string(LU,key,line,ierr,dbg)

use Definitions, only: iwp, u6

implicit none
integer(kind=iwp), intent(in) :: LU
character(len=*), intent(in) :: key
character(len=*), intent(out) :: line
integer(kind=iwp), intent(out) :: ierr
logical(kind=iwp), intent(in) :: dbg
integer(kind=iwp) :: ios, num_read

ierr = 0
num_read = 0

rewind(LU)
do
  read(LU,'(a)',iostat=ios) line

  if (ios /= 0) then
    !write(u6,'(A,i0,2A)') 'file_advance_to_string:: error reading line: LU=',LU,' key=',key
    exit
  end if

  num_read = num_read+1

  if (index(line,trim(key),kind=iwp) /= 0) return
end do

line = ''
ierr = 1

if (dbg) then
  write(u6,'(a)')
  write(u6,'(a)') 'FILE_ADVANCE_TO_STRING - Warning!'
  write(u6,'(a)') '  Did not find the key:'
  write(u6,'(a)') '    '//trim(key)
  write(u6,'(a,i6)') '  Number of lines read was ',num_read
end if

end subroutine file_advance_to_string
