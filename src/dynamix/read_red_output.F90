!***********************************************************************
! This file is part of OpenMolcas.                                     *
!                                                                      *
! OpenMolcas is free software; you can redistribute it and/or modify   *
! it under the terms of the GNU Lesser General Public License, v. 2.1. *
! OpenMolcas is distributed in the hope that it will be useful, but it *
! is provided "as is" and without any express or implied warranties.   *
! For more details see the full text of the license in the file        *
! LICENSE or in <http://www.gnu.org/licenses/>.                        *
!                                                                      *
! Copyright (C) 2020, Morgane Vacher                                   *
!***********************************************************************
!
! *********************************************************************
! *                                                                   *
! * Subroutine to read output files of python script.                 *
! *                                                                   *
! * 19/06/2023                                                        *
! * Morgane Vacher                                                    *
! *                                                                   *
! *********************************************************************

subroutine read_red_output(dat,natom)

! use stdalloc, only: mma_Allocate, mma_Deallocate
use Definitions, only: wp, iwp
! use Constants, only: Angstrom

implicit none
integer(kind=iwp) :: LU, i, EOF
integer(kind=iwp), intent(in) :: natom
real(kind=wp), intent(out) :: dat(natom*3)
integer(kind=iwp), external :: IsFreeUnit
character(len=16) :: line

! write interface input file
LU = IsFreeUnit(31)
call Molcas_Open(LU,'RED_OUTPUT')
do
  read(LU,100,iostat=EOF) line
  if (EOF < 0) exit
  select case (line)
    case ('[DATA]')
      do i=1,natom
         read(LU,*) dat((i-1)*3+1:(i-1)*3+3)
      end do
    case default
  end select
end do
close(LU)

! clean up

return

100 format(a)

end subroutine read_red_output
