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
!
! Write the coordinates to a file in xyz format

subroutine DxCoord(natom,atom,xyz,hybrid)

use Constants, only: Angstrom
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: natom
character(len=2), intent(in) :: atom(natom)
real(kind=wp), intent(in) :: xyz(natom*3)
logical(kind=iwp), intent(in) :: hybrid
integer(kind=iwp) :: filenum, i, j
logical(kind=iwp) :: exists
character(len=9) :: filename
integer(kind=iwp), external :: IsFreeUnit

if (.not. hybrid) then
  filenum = IsFreeUnit(81)
  filename = 'md.xyz'
  call OpnFl(filename,filenum,exists)
  call Append_file(filenum)
  write(filenum,'(I5,/)') natom
  do i=1,natom
    write(filenum,100) atom(i),(Angstrom*xyz(3*(i-1)+j),j=1,3)
  end do
  close(filenum)
else
  filenum = IsFreeUnit(81)
  filename = 'md.prmcrd'
  call OpnFl(filename,filenum,exists)
  call Append_file(filenum)
  write(filenum,'(/,I6)') natom
  write(filenum,'(6F12.7)') (Angstrom*xyz(i),i=1,3*natom)
  close(filenum)
  filenum = IsFreeUnit(filenum)
  filename = 'vmd.mdcrd'
  call OpnFl(filename,filenum,exists)
  call Append_file(filenum)
  write(filenum,'(10F8.3)') (Angstrom*xyz(i),i=1,3*natom)
  close(filenum)
end if

100 format(1x,a2,3f15.8)

end subroutine DxCoord
