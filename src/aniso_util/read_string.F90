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

subroutine read_string(LU,key,length,s,dbg)

use Definitions, only: iwp, u6

implicit none
integer(kind=iwp), intent(in) :: LU, length
character(len=*), intent(in) :: key
character(len=length), intent(out) :: s
logical(kind=iwp), intent(in) :: dbg
integer(kind=iwp) :: i, ierr
character(len=500) :: c, f, line

if (dbg) then
  write(u6,*) 'read_string::    key =',trim(key)
  write(u6,*) 'read_string:: length =',length
end if
write(f,'(A,i0,2A)') '"(A',length,')"'
write(u6,'(2A)') 'format =',trim(f)
call xFlush(u6)
rewind(LU)
call file_advance_to_string(LU,key,line,ierr,dbg)
read(LU,f,iostat=ierr) c
write(u6,'(2A)') 'c =',trim(c)
write(s,'(A)') trim(c)

do i=1,len(trim(LINE),kind=iwp)
  read(LINE,'(A500)') c
  write(s,'(A)') trim(c)
  if (dbg) write(u6,*) 'read_string::   c =',trim(c)
  call xFlush(u6)
end do

end subroutine read_string
