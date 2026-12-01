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

subroutine read_1d_complex_array(LU,key,n,array,dbg)

use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Zero
use Definitions, only: wp, iwp, u6

implicit none
integer(kind=iwp), intent(in) :: LU, n
character(len=*), intent(in) :: key
complex(kind=wp), intent(out) :: array(n)
logical(kind=iwp), intent(in) :: dbg
integer(kind=iwp) :: i, ierr
character(len=500) :: line
real(kind=wp), allocatable :: ri(:), rr(:)

ierr = 0
if (n <= 0) then
  call WarningMessage(1,'read_1d_complex_array:: nothing to read. Array size = 0.')
  return
end if
rewind(LU)
call file_advance_to_string(LU,key,line,ierr,dbg)

read(LU,*,iostat=ierr) i
if (ierr /= 0) call WarningMessage(2,'read_1d_complex_array:: Something went wrong reading key'//trim(key))
if (dbg) then
  write(u6,*) 'read_1d_complex_array:: key =',trim(key)
  write(u6,*) 'read_1d_complex_array::   n =',i
end if
if ((i /= n)) call WarningMessage(2,'read_1d_complex_array:: sizes of the array are different from the ones used to CALL this '// &
                                  'SUBROUTINE')
call mma_allocate(rr,n,label='rr')
call mma_allocate(ri,n,label='ri')
rr(:) = Zero
ri(:) = Zero
read(LU,*,iostat=ierr) (rr(i),ri(i),i=1,n)
if (ierr /= 0) call WarningMessage(2,'read_1d_complex_array:: Something went wrong reading the array.')
if (dbg) write(u6,*) 'read_1d_complex_array:: array =',(rr(i),ri(i),i=1,n)
array(:) = cmplx(rr(:),ri(:),kind=wp)
call mma_deallocate(rr)
call mma_deallocate(ri)

end subroutine read_1d_complex_array
