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

subroutine close_datafile(DATA_FILE)

use Definitions, only: iwp

implicit none
integer(kind=iwp), intent(in) :: DATA_FILE
integer(kind=iwp) :: ierr

ierr = 0
close(DATA_FILE,iostat=ierr)
if (ierr /= 0) call WarningMessage(2,'close_datafile:: Something went wrong closing DATA_FILE')

end subroutine close_datafile
