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

subroutine open_datafile_write(DATA_FILE,DATA_FILE_NAME)

use Definitions, only: iwp

implicit none
integer(kind=iwp), intent(in) :: DATA_FILE
character(len=180), intent(in) :: DATA_FILE_NAME
!#ifdef _ALONE_
!integer :: ierr
!#endif

!#ifdef _ALONE_
!ierr = 0
!open(DATA_FILE,file=DATA_FILE_NAME,form='formatted',status='old',access='sequential',action='write',iostat=ierr )
!if (ierr /= 0) call WarningMessage(2,'open_datafile_write:: Something went wrong opening DATA_FILE')
!#else
call molcas_open(DATA_FILE,DATA_FILE_NAME)
!#endif

end subroutine open_datafile_write
