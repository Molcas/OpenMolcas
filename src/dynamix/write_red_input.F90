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
! * Subroutine to write input files for python script.                *
! *                                                                   *
! * 13/11/2024                                                        *
! * Morgane Vacher                                                    *
! *                                                                   *
! *********************************************************************

subroutine write_red_input(dat,geom,natom)

use stdalloc, only: mma_Allocate, mma_Deallocate
use Definitions, only: wp, iwp
! use Constants, only: Angstrom

implicit none
integer(kind=iwp) :: LU, i
integer(kind=iwp), intent(in) :: natom
real(kind=wp), intent(in) :: dat(natom*3), geom(natom*3)
real(kind=wp), allocatable :: Mass(:)
integer(kind=iwp), external :: IsFreeUnit

! read data from RUNFILE
call mma_allocate(Mass,natom)
call GetMassDx(Mass,natom)

! write interface input file
LU = IsFreeUnit(31)
call Molcas_Open(LU,'RED_INPUT')
write(LU,100) '[DATA]'
do i=1,natom
  write(LU,101) dat((i-1)*3+1:(i-1)*3+3)
end do
write(LU,100) '[MASS]'
do i=1,natom
  write(LU,102) Mass(i)
end do
write(LU,100) '[GEOM]'
do i=1,natom
  write(LU,101) geom((i-1)*3+1:(i-1)*3+3)
end do
close(LU)

! clean up
call mma_deallocate(Mass)

return

100 format(a)
101 format(3f20.12)
102 format(f20.12)

end subroutine Write_Red_Input
