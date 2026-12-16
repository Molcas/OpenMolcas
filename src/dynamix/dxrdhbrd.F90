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
! Read in the atom names, coordinates and forces from files
! fixforce.dmx and prmcrd2.

subroutine DxRdHbrd(natom,atom,xyz,force)

use BLAS_wrappers, only: dscal_
use Constants, only: One, Angstrom, auTokJ, rNAVO
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: natom
character(len=2), intent(out) :: atom(natom)
real(kind=wp), intent(out) :: xyz(natom*3), force(natom*3)
integer(kind=iwp) :: filenum, i, j, natom2
character(len=80) :: filename
real(kind=wp), parameter :: a2bohr = One/Angstrom, conv = Angstrom/(rNAVO*auTokJ)
integer(kind=iwp), external :: IsFreeUnit

! The parameter conv converts the forces from hartree/bohr
!                    to kJ/mole/angstrom  => 1/4961.47525891
!             a2bohr converts the coordinates from angstrom
!                    to bohr              => 1/0.52917721090

filenum = IsFreeUnit(81)
filename = 'fixforce.dmx'
call Molcas_Open(filenum,filename)
read(filenum,*)
do i=1,natom
  read(filenum,101) (force((i-1)*3+j),j=1,3),atom(i)
end do
close(filenum)

! Convert forces from kJ/mole/angstrom to hartree/bohr

call dscal_(3*natom,conv,force,1)

! Read coordinates from fiel 'prmcrd2' and check for consistency
! with forces.

filenum = IsFreeUnit(filenum)
filename = 'prmcrd2'
call Molcas_Open(filenum,filename)
read(filenum,'(/,I6)') natom2
if (natom2 /= natom) call WarningMessage(2,'Inconsistency between coordinates')
read(filenum,102) (xyz(i),i=1,natom*3)
close(filenum)

! Convert coordinates from angstrom to bohr

call dscal_(3*natom,a2bohr,xyz,1)

101 format(3es21.14,a)
102 format(6f12.7)

end subroutine DxRdHbrd
