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
!           LOW LEVEL READING SUBROUTINE
!----------------------------------------------------------------------!

subroutine read_4d_size(LU,key,n1,n2,n3,n4,dbg)

use Definitions, only: iwp, u6

implicit none
integer(kind=iwp), intent(in) :: LU
character(len=*), intent(in) :: key
integer(kind=iwp), intent(out) :: n1, n2, n3, n4
logical(kind=iwp), intent(in) :: dbg
integer(kind=iwp) :: ierr
character(len=500) :: line

ierr = 0
n1 = 0
n2 = 0
n3 = 0
n4 = 0
rewind(LU)
call file_advance_to_string(LU,key,line,ierr,dbg)
read(LU,*,iostat=ierr) n1,n2,n3,n4
if (ierr /= 0) call WarningMessage(2,'read_4d_size:: Something went wrong reading key'//trim(key))
if (dbg) then
  write(u6,*) 'read_4d_size:: key =',trim(key)
  write(u6,*) 'read_4d_size::  n1 =',n1
  write(u6,*) 'read_4d_size::  n2 =',n2
  write(u6,*) 'read_4d_size::  n3 =',n3
  write(u6,*) 'read_4d_size::  n4 =',n4
end if

end subroutine read_4d_size
