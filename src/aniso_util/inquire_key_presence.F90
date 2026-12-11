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

function inquire_key_presence(LU,key)

use Definitions, only: iwp

implicit none
logical(kind=iwp) :: inquire_key_presence
integer(kind=iwp), intent(in) :: LU
character(len=*), intent(in) :: key
integer(kind=iwp) :: ios
character(len=500) :: line

inquire_key_presence = .false.
rewind(LU)
do
  read(LU,'(a)',iostat=ios) line
  if (ios /= 0) call WarningMessage(1,'inquire_key_presence:: error reading line')
  if (index(line,trim(key),kind=iwp) /= 0) then
    inquire_key_presence = .true.
    return
  end if
end do
line = ''

end function inquire_key_presence
