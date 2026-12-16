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

subroutine read_4d_complex_array(LU,key,n1,n2,n3,n4,array,dbg)

use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Zero
use Definitions, only: wp, iwp, u6

implicit none
integer(kind=iwp), intent(in) :: LU, n1, n2, n3, n4
character(len=*), intent(in) :: key
complex(kind=wp), intent(out) :: array(n1,n2,n3,n4)
logical(kind=iwp), intent(in) :: dbg
integer(kind=iwp) :: i, ierr, j, k, l
character(len=500) :: line
real(kind=wp), allocatable :: ri(:,:,:,:), rr(:,:,:,:)

ierr = 0
if ((n1 <= 0) .or. (n2 <= 0) .or. (n3 <= 0) .or. (n4 <= 0)) then
  call WarningMessage(1,'read_4d_complex_array:: nothing to read. Array size = 0.')
  if (dbg) then
    write(u6,*) 'read_4d_complex_array::   n1 =',n1
    write(u6,*) 'read_4d_complex_array::   n2 =',n2
    write(u6,*) 'read_4d_complex_array::   n3 =',n3
    write(u6,*) 'read_4d_complex_array::   n4 =',n4
  end if
  return
end if
rewind(LU)
call file_advance_to_string(LU,key,line,ierr,dbg)

read(LU,*,iostat=ierr) i,j,k,l
if (ierr /= 0) call WarningMessage(2,'read_4d_complex_array:: Something went wrong reading key'//trim(key))
if (dbg) then
  write(u6,*) 'read_4d_complex_array:: key =',trim(key)
  write(u6,*) 'read_4d_complex_array::  n1 =',i
  write(u6,*) 'read_4d_complex_array::  n2 =',j
  write(u6,*) 'read_4d_complex_array::  n3 =',k
  write(u6,*) 'read_4d_complex_array::  n4 =',l
end if
if ((i /= n1) .or. (j /= n2) .or. (k /= n3) .or. (l /= n4)) &
  call WarningMessage(2,'read_4d_complex_array:: sizes of the array are different from the ones used to CALL this SUBROUTINE')
call mma_allocate(rr,n1,n2,n3,n4,label='rr')
call mma_allocate(ri,n1,n2,n3,n4,label='ri')
rr(:,:,:,:) = Zero
ri(:,:,:,:) = Zero
do i=1,n1
  do j=1,n2
    do k=1,n3
      read(LU,*,iostat=ierr) (rr(i,j,k,l),ri(i,j,k,l),l=1,n4)
      if (ierr /= 0) call WarningMessage(2,'read_4d_real_array:: Something went wrong reading the array.')
      if (dbg) write(u6,*) 'read_4d_real_array::  i,j,k =',i,j,k
    end do
  end do
end do
array(:,:,:,:) = cmplx(rr(:,:,:,:),ri(:,:,:,:),kind=wp)
call mma_deallocate(rr)
call mma_deallocate(ri)

end subroutine read_4d_complex_array
