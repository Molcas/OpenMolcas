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
!           HIGH LEVEL READING SUBROUTINE
!----------------------------------------------------------------------!

subroutine read_stev_cfp(DATA_FILE,s,n,cfp,dbg)

use Constants, only: Zero
use Definitions, only: wp, iwp, u6

implicit none
integer(kind=iwp), intent(in) :: DATA_FILE, n   ! 2J+1, or 2L+1, i.e. the dimension of the J or L multiplet
character(len=*), intent(in) :: s
real(kind=wp), intent(out) :: cfp(n-1,-(n-1):n-1)
logical(kind=iwp), intent(in) :: dbg
integer(kind=iwp) :: i, ierr, ik, iq, k, q
character(len=500) :: line

ierr = 0
if ((n <= 0)) then
  call WarningMessage(1,'read_stev_cfp_'//trim(s)//':: nothing to read. Array size = 0.')
  return
end if
CFP(:,:) = Zero

rewind(DATA_FILE)
call file_advance_to_string(DATA_FILE,'$stev_cfp_'//trim(s),line,ierr,dbg)

read(DATA_FILE,*,iostat=ierr) i
if (i /= n) call WarningMessage(2,'read_stev_cfp_'//trim(s)//':: size of the multiplet is not the same i/=n')

! if key is found, THEN read the data
if (ierr == 0) then
  do k=2,n-1,2
    do q=-k,k,2
      read(DATA_FILE,*,iostat=ierr) ik,iq,cfp(ik,iq)
      if (ierr /= 0) call WarningMessage(2,'read_stev_cfp_'//trim(s)//':: Something went wrong reading the array.')
      if (dbg) write(u6,*) 'read_stev_cfp_'//trim(s)//'::  k, q =',k,q
    end do
  end do
end if

end subroutine read_stev_cfp
