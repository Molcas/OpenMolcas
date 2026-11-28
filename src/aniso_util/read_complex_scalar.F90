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

subroutine read_complex_scalar(LU,key,c,dbg)

use Constants, only: Zero, cZero
use Definitions, only: wp, iwp, u6

implicit none
integer(kind=iwp), intent(in) :: LU
character(len=*), intent(in) :: key
complex(kind=wp), intent(out) :: c
logical(kind=iwp), intent(in) :: dbg
integer(kind=iwp) :: ierr
real(kind=wp) :: ri, rr
character(len=500) :: line

ierr = 0
rr = Zero
ri = Zero
c = cZero
rewind(LU)
call file_advance_to_string(LU,key,line,ierr,dbg)
read(LU,*,iostat=ierr) rr,ri
if (ierr /= 0) call WarningMessage(2,'read_complex_scalar:: Something went wrong reading key'//trim(key))
if (dbg) then
  write(u6,*) 'read_complex_scalar::   key =',trim(key)
  write(u6,*) 'read_complex_scalar:: (r,i) =',rr,ri
  write(u6,*) 'read_complex_scalar::     c =',c
end if
c = cmplx(rr,ri,kind=wp)

end subroutine read_complex_scalar
