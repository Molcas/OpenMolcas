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
! This Subroutine reads in the velocities from the file 'velocity.xyz'

subroutine DxRdVel(vel,natom)

use Constants, only: Zero
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: natom
real(kind=wp), intent(out) :: vel(natom*3)
integer(kind=iwp) :: filenum, i, j
character(len=180) :: VelLine
character(len=80) :: filename
integer(kind=iwp), external :: IsFreeUnit
character(len=180), external :: Get_Ln

filenum = IsFreeUnit(81)
filename = 'velocity.xyz'
call Molcas_Open(filenum,filename)
vel(:) = Zero
do i=1,natom
  VelLine = Get_Ln(filenum)
  call UpCase(VelLine)
  do j=1,3
    call Get_F(j,vel(3*(i-1)+j),1)
  end do
end do
!read(filenum,100) (vel(i),i=1,3*natom3)
close(filenum)

!100 format(3es18.10)

end subroutine DxRdVel
