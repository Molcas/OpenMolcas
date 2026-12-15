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
! Copyright (C) 2006, Igor Schapiro                                    *
!               2026, Morgane Vacher                                   *
!               2026, Alessandro Nicola Nardi                          *
!***********************************************************************
!
! *********************************************************************
! *                                                                   *
! * Verlet algorithm - initial step: calculates the new positions for *
! * the next time step based on current geometry and velocity.        *
! *                                                                   *
! * 28/06/2023                                                        *
! * Morgane Vacher                                                    *
! *                                                                   *
! * If the RED keyword is given, performs dynamics in reduced         *
! * dimensionality by projecting the forces or geometry onto a        *
! * reduced-dimensionality subspace by an external Python script.     *
! *                                                                   *
! * 15/12/2026                                                        *
! * Morgane Vacher, Alessandro Nicola Nardi                           *
! *                                                                   *
! *********************************************************************

subroutine Verlet_init(irc)

#ifdef _HDF5_
use mh5, only: mh5_put_dset
use Dynamix_Globals, only: dyn_geom, dyn_time !, dyn_vel, dyn_etot
#endif
use Dynamix_Globals, only: DT, iPrint, PIN, POUT, THERMO, lRed, RedDyn
use PrintLevel, only: USUAL, INSANE
use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Zero, Two ! Angstrom, Zero, Two, Half, kBoltzmann, auTokJ, Three, OneHalf
use Definitions, only: wp, iwp, u6

implicit none
integer(kind=iwp), intent(out) :: irc
integer(kind=iwp) :: n, natom, natom2, i, j, status ! filenum, nsAtom, status
real(kind=wp) :: DT_2, DTSQ2, time, RMS ! scalfac, tempNow, tolerance, DT_2, DTSQ2, Ekin, time, totimpl, RMS, Epot, Etot, Etot0, Ekin_target, EtotLastPoint
character(len=15) :: caption
character(len=80) :: lastline, filename
character(len=600) :: command
character(len=180) :: InFile, OutFile
logical(kind=iwp) :: hybrid, qmmm ! , found
real(kind=wp), allocatable :: vel(:), xyz(:), force(:), Mass(:), tstxyz(:), force2(:), xyz2(:) ! Coord(:), vel(:), xyz(:), force(:), Mass(:), tstxyz(:), force2(:), xyz2(:)
character(len=2), allocatable :: atom(:), atom2(:)
! integer(kind=iwp), external :: IsFreeUnit
#include "warnings.h"
! real(kind=wp), parameter :: kb = kBoltzmann/(auTokJ*1.0e3_wp)

if (IPRINT == INSANE) write(u6,*) ' Entering Verlet'

write(u6,*) '*** Verlet algorithm - initial step ***'

! Check for QM/MM calculation
filename = 'comqum.dat'
call F_INQUIRE(filename,hybrid)
hybrid = .false.
if (hybrid) then
  write(u6,*) 'Hybrid not implemented with Verlet. Please use VelVerlet.'
  call Abend()
end if
qmmm = .false.
call DecideOnESPF(qmmm)
if (qmmm) then
  write(u6,*) 'QMMM not implemented with Verlet. Please use VelVerlet.'
  call Abend()
end if

! Read atom, their coordinates and forces
call DxRdNAtomStnd(natom)

call mma_allocate(vel,natom*3)
call mma_allocate(xyz,natom*3)
call mma_allocate(force,natom*3)
call mma_allocate(tstxyz,natom*3)
call mma_allocate(Mass,natom)
call mma_allocate(atom,natom)

call DxRdStnd(natom,atom,xyz,force)

call Get_dScalar('MD_time',time)

! Read the velocities
call Get_Velocity(vel,3*natom)

! Initialize the Mass variable
call GetMassDx(Mass,natom)

! Check if dynamics in reduced dimensionality
if (POUT /= 0) then
  call project_out_for(force,natom)
else if (PIN /= natom*3) then
  call project_in_for(force,natom)
! Dimensionality reduction applied on the gradient
else if ((lRed) .and. (trim(RedDyn(2))=='force')) then
  call write_red_input(force,xyz,natom)
  call PrgmTranslate('RED_INPUT',InFile,n)
  call PrgmTranslate('RED_OUTPUT',OutFile,n)
  command='python transformer.py '//trim(InFile)//' '//trim(Outfile)//' '// &
                             trim(RedDyn(1))//' force '//trim(RedDyn(3))
  write(u6,*) command
  ! call execute_command_line(command, wait=.TRUE., exitstat=status)
  call systemf(trim(command),status)
  call read_red_output(force,natom)
end if

!--------------------------------------------------------------------C
! CANONICAL ENSEMBLE
!--------------------------------------------------------------------C
if (THERMO == 2) then
  call NhcThermo(vel)
end if

!--------------------------------------------------------------------C
! Write out the old coordinates

call DxRdNAtomStnd(natom2)
call mma_allocate(xyz2,natom*3)
call mma_allocate(force2,natom*3)
call mma_allocate(atom2,natom)
call DxRdStnd(natom2,atom2,xyz2,force2)
!if (iPrint > VERBOSE) then
caption = 'Old Coordinates'
lastline = ''
call DxPtTableCo(caption,time,natom2,atom2,xyz2,lastline,Mass,force)
!end if
! Save on RUNFILE
call Put_dArray('Prev_Geom',xyz2,natom2*3)

!Definition of the time step
DT_2 = DT/Two
DTSQ2 = DT*DT_2
! Ekin = Zero
RMS = Zero
! totimpl = Zero

do i=1,natom
  do j=1,3
    !** Root mean square deviation ****************************
    tstxyz(3*(i-1)+j) = xyz(3*(i-1)+j)
    !**********************************************************
    xyz(3*(i-1)+j) = xyz(3*(i-1)+j)+DT*vel(3*(i-1)+j)+DTSQ2*force(3*(i-1)+j)/Mass(i)
    !**********************************************************
    RMS = RMS+(tstxyz(3*(i-1)+j)-xyz(3*(i-1)+j))**2
  end do
end do

! Check if dynamics in reduced dimensionality
! Dimensionality reduction applied on the geometry
if ((lRed) .and. (trim(RedDyn(2))=='geom')) then
  call write_red_input(xyz,xyz,natom)
  call PrgmTranslate('RED_INPUT',InFile,n)
  call PrgmTranslate('RED_OUTPUT',OutFile,n)
  command='python transformer.py '//trim(InFile)//' '//trim(Outfile)//' '// &
                             trim(RedDyn(1))//' geom '//trim(RedDyn(3))
  write(u6,*) command
  ! call execute_command_line(command, wait=.TRUE., exitstat=status)
  call systemf(trim(command),status)
  call read_red_output(xyz,natom)

  !** Root mean square deviation ****************************
  RMS = Zero
  do i=1,natom
    do j=1,3
      RMS = RMS+(tstxyz(3*(i-1)+j)-xyz(3*(i-1)+j))**2
    end do
  end do
end if

RMS = sqrt(RMS/natom)

time = time+DT

! Output
if (iPrint >= USUAL) then
  write(u6,400) 'Molecular Dynamics specifications (time = ',time,' a.u.)'
  write(u6,'(5X,A,/)') '=========================================='
  write(u6,402) 'RMS deviation ',RMS,'Bohr'
end if

! Set the initialization flag and save the current time-value
call Put_dScalar('MD_Time',time)
#ifdef _HDF5_
call mh5_put_dset(dyn_time,time)
#endif

! Write out the new coordinates
caption = 'New Coordinates'
lastline = ''
call DxPtTableCo(caption,time,natom,atom,xyz,lastline,Mass,force)

! Write coordinates to output file

!#ifdef _DEBUGPRINT_
!write(u6,*) ' Dynamix calls 2 DxCoord.'
!#endif
call DxCoord(natom,atom,xyz,hybrid)
!#ifdef _DEBUGPRINT_
!write(u6,*) ' Dynamix back from 2 DxCoord.'
!#endif

! Save the new coordinates

call Put_Coord_Full(xyz,natom)
# ifdef _HDF5_
call mh5_put_dset(dyn_geom,xyz)
# endif

call mma_deallocate(vel)
call mma_deallocate(xyz)
call mma_deallocate(force)
call mma_deallocate(tstxyz)
call mma_deallocate(Mass)
call mma_deallocate(atom)
call mma_deallocate(xyz2)
call mma_deallocate(force2)
call mma_deallocate(atom2)

! The return code is set in order to continue the loop

irc = _RC_ALL_IS_WELL_

return

400 format(5x,a,f8.1,a)
! 401 format(5x,a,3x,e11.4)
402 format(5x,a14,8x,d11.4,1x,a)
! 403 format(/,i5)
! 404 format(6f12.7)
! 405 format(5x,a22,d11.4,1x,a)

end subroutine Verlet_init
