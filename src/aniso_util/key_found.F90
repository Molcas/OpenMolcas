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
!           BASIC FILE FUNCTION
!----------------------------------------------------------------------!

function key_found(DATA_FILE,key,dbg)

use Definitions, only: iwp

implicit none
logical(kind=iwp) :: key_found
integer(kind=iwp), intent(in) :: DATA_FILE
character(len=*), intent(in) :: key
logical(kind=iwp), intent(in) :: dbg
integer(kind=iwp) :: ierr
character(len=500) :: line

ierr = 0
key_found = .false.
rewind(DATA_FILE)
call file_advance_to_string(DATA_FILE,key,line,ierr,dbg)
if (index(line,trim(key),kind=iwp) /= 0) key_found = .true.

end function key_found
