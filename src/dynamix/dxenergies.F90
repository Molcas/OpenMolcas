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
! Write out a summary of energies in CSV format

subroutine DxEnergies(time,Epot,Ekin,Etot)

use stdalloc, only: mma_allocate, mma_deallocate
use Definitions, only: wp, iwp

implicit none
real(kind=wp), intent(in) :: time, Epot, Ekin, Etot
integer(kind=iwp) :: filenum, i, n, nEnergies
logical(kind=iwp) :: exists, RootCheck
character(len=24) :: frmt
character(len=12) :: filename
real(kind=wp), allocatable :: Energies(:)
integer(kind=iwp), external :: IsFreeUnit

filename = 'md.energies'

RootCheck = .false.

call Qpg_iScalar('Relax CASSCF root',RootCheck)

filenum = IsFreeUnit(81)
call OpnFl(filename,filenum,exists)
call Append_file(filenum)
if (.not. exists) write(filenum,'(3X,A4,10X,A4,2(17X,A4))') 'time','Epot','Ekin','Etot'
frmt = '(f8.2,   (2x,es19.12))'

if (RootCheck) then
  call Get_iScalar('Number of roots',nEnergies)
  call mma_allocate(Energies,nEnergies,label='MS energies')
  call Get_dArray('Last energies',Energies,nEnergies)
  n = nEnergies+3
  write(frmt(7:9),'(i3)') n
  write(filenum,frmt) time,Epot,Ekin,Etot,(Energies(i),i=1,nEnergies)
  call mma_deallocate(Energies)
else
  n = 3
  write(frmt(7:9),'(i3)') n
  write(filenum,frmt) time,Epot,Ekin,Etot
end if
close(filenum)

end subroutine DxEnergies
