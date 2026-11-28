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

subroutine write_stev_cfp(ANISO_FILE,s,n,cfp,dbg)

use Constants, only: Ten
use Definitions, only: wp, iwp, u6

implicit none
integer(kind=iwp), intent(in) :: ANISO_FILE, n   ! 2J+1, or 2L+1, i.e. the dimension of the J or L multiplet
character(len=*), intent(in) :: s
real(kind=wp), intent(in) :: cfp(n-1,-(n-1):n-1)
logical(kind=iwp), intent(in) :: dbg
integer(kind=iwp) :: ierr, k, q
character(len=500) :: line
character(len=30) :: FMTCFP = '(2(I0,1x),ES22.14)'
real(kind=wp), parameter :: MINIMAL_REAL = tiny(MINIMAL_REAL)*Ten

! s takes the value:
! 'L' == CFP for a term
! 'J' == CFP for a spin-orbit multiplet

ierr = 0
if ((n <= 0)) then
  call WarningMessage(1,'write_stev_cfp_'//trim(s)//' :: nothing to write. Array size = 0.')
  return
end if

if ((trim(s) /= 'l') .or. (trim(s) /= 'j')) then
  call WarningMessage(1,'write_stev_cfp_'//trim(s)//' :: the parameter s='//trim(s)// &
                      'is not understood. RETURN without writing cfp')
  return
end if

if (sum(abs(cfp)) <= MINIMAL_REAL) call WarningMessage(1,'write_stev_cfp_'//trim(s)//':: all array elements are zero = 0.')

rewind(ANISO_FILE)
call file_advance_to_string(ANISO_FILE,'$stev_cfp_'//trim(s),line,ierr,dbg)

if (ierr /= 0) then
  write(ANISO_FILE,'(A)',iostat=ierr)
  write(ANISO_FILE,'(A)',iostat=ierr) '$stev_cfp_'//trim(s)
end if

! if key is found, THEN rewrite the data
write(ANISO_FILE,*,iostat=ierr) n
do k=2,n-1,2
  do q=-k,k,2
    if (abs(cfp(k,q)) > MINIMAL_REAL) write(ANISO_FILE,FMTCFP,iostat=ierr) k,q,cfp(k,q)
    if (ierr /= 0) call WarningMessage(2,'write_stev_cfp_'//trim(s)//':: Something went wrong writing the array.')
    if (dbg) write(u6,*) 'write_stev_cfp_'//trim(s)//'::  k, q =',k,q
  end do
end do
write(ANISO_FILE,'(A)',iostat=ierr)
call xFlush(ANISO_FILE)

end subroutine write_stev_cfp
