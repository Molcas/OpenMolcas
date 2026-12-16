!***********************************************************************
! This file is part of OpenMolcas.                                     *
!                                                                      *
! OpenMolcas is free software; you can redistribute it and/or modify   *
! it under the terms of the GNU Lesser General Public License, v. 2.1. *
! OpenMolcas is distributed in the hope that it will be useful, but it *
! is provided "as is" and without any express or implied warranties.   *
! For more details see the full text of the license in the file        *
! LICENSE or in <http://www.gnu.org/licenses/>.                        *
!***********************************************************************

subroutine fmm_open(LU,FName,wrmode)

use Definitions, only: iwp

implicit none
integer(kind=iwp), intent(inout) :: LU
character(len=*), intent(in) :: FName
logical(kind=iwp), intent(in) :: wrmode
integer(kind=iwp) :: f_iostat
logical(kind=iwp) :: is_error
integer(kind=iwp), external :: IsFreeUnit

LU = IsFreeUnit(LU)
if (wrmode) then
  call molcas_open_ext2(LU,FName,'SEQUENTIAL','UNFORMATTED',f_iostat,.false.,0,'REPLACE',is_error)
else
  call molcas_open_ext2(LU,FName,'SEQUENTIAL','UNFORMATTED',f_iostat,.false.,0,'OLD',is_error)
end if

end subroutine fmm_open
