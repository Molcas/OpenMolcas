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

subroutine Dynamix(iReturn)

#ifdef _HDF5_
use mh5, only: mh5_close_file, mh5_put_dset
use Dynamix_Globals, only: dyn_etot, dyn_etot0, dyn_fileid, dyn_nh, dyn_vel, File_H5Res, lH5Restart
#endif
use Dynamix_Globals, only: DT, Gromacs, iQ1, iQ2, iVx1, iVx2, iX1, iX2, lRed, nh, PIN, POUT, RedDyn, RESTART, TEMP, THERMO, VELO, &
                           VelVer, Verlet, VV_First, VV_Second
use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Zero, One, Three, Half, auTofs, auTokJ, kBoltzmann
use Definitions, only: wp, iwp, u6

implicit none
integer(kind=iwp), intent(out) :: iReturn
integer(kind=iwp), parameter :: nTasks = 3
integer(kind=iwp) :: i, irc, iseed, iTask, Itr, j, LuInput, maxHop, mTasks, MxItr, natom, nFlag, Task(nTasks), status
real(kind=wp) :: arg, buffer, Ekin, Epot, Etot0, Freq, mean, NHC(nh), Q1, Q2, Sigma, time, val
logical(kind=iwp) :: Exists, Found, lHop
character(len=16) :: StdIn
character(len=15) :: caption
character(len=600) :: command
character(len=180) :: InFile, OutFile
integer(kind=iwp) :: n
character(len=8) :: ENV, JOB1, JOB2, Method
real(kind=wp), allocatable :: force(:), Mass(:), pcoo(:,:), vel(:), xyz(:)
character(len=2), allocatable :: atom(:)
real(kind=wp), parameter :: kb = kBoltzmann/(auTokJ*1.0e3_wp)
integer(kind=iwp), external :: AixRm, IsFreeUnit, IsStructure

#include "warnings.h"

iReturn = 99

! Initialize Dynamix and set default values

#ifdef _DEBUGPRINT_
write(u6,*) ' Dynamix calls Init_Dynamix.'
#endif
call Init_Dynamix()
#ifdef _DEBUGPRINT_
write(u6,*) ' Dynamix back from Init_Dynamix.'
#endif

! Read the input

#ifdef _HDF5_
call cre_dyn()
#endif
#ifdef _DEBUGPRINT_
write(u6,*) ' Dynamix calls Readin_Dynamix.'
#endif
call Readin_Dynamix(Task,nTasks,mTasks)
#ifdef _DEBUGPRINT_
write(u6,*) ' Dynamix back from Readin_Dynamix.'
#endif

! Check if this is an initial run of Dynamix

call Qpg_dScalar('MD_Time',Found)

#ifdef _HDF5_
if (.not. found .and. lH5Restart) then
  call restart_dynamix(file_h5res)
  found = .true.
end if
#endif

! Generate or read velocities if this is an initial run

if (.not. Found) then
  ! Check if the RESTART keyword was used.
  if (RESTART == Zero) then
    time = Zero
  else
    time = RESTART
    write(u6,'(5X,A,T55,F9.2,A)') 'MD restart time = ',RESTART,' a.u.'
  end if

  call Put_dScalar('MD_Time',time)
  call Get_nAtoms_Full(natom)

  call mma_allocate(atom,natom)
  call mma_allocate(Mass,natom)
  call mma_allocate(vel,natom*3)
  call mma_allocate(xyz,natom*3)
  call mma_allocate(force,natom*3)

  call Get_Name_Full(atom)
  call GetMassDx(Mass,natom)

  ! Initialize Thermostat Variables

  if (THERMO == 2) then
    Freq = One/(22.0_wp/auTofs)
    Q1 = Three*natom*TEMP*Kb/(Freq*Freq)
    Q2 = TEMP*Kb/(Freq*Freq)

    NHC(iQ1) = Q1
    NHC(iQ2) = Q2
    NHC(iX1) = Zero
    NHC(iX2) = Zero
    NHC(iVx1) = Zero
    NHC(iVx2) = Zero

    call Put_NHC(NHC,nh)
#   ifdef _HDF5_
    call mh5_put_dset(dyn_nh,NHC)
#   endif

  end if

  ! Check if nuclear coordinates to project out from the dynamics
  if ((POUT == 0) .and. (PIN == natom*3)) then
    write(u6,'(5X,A,T55)') 'Dynamics in full dimensionality.'
  else
    write(u6,'(5X,A,T55)') 'Dynamics in reduced dimensionality.'
    if (POUT /= 0) then
      call mma_allocate(pcoo,POUT,natom*3)
      call DxRdOut(pcoo,POUT,natom)
      ! Save on RUNFILE
      call Put_dArray('Proj_Coord',pcoo,POUT*natom*3)
    else if (PIN /= natom*3) then
      call mma_allocate(pcoo,PIN,natom*3)
      call DxRdIn(pcoo,PIN,natom)
      ! Save on RUNFILE
      call Put_dArray('Keep_Coord',pcoo,PIN*natom*3)
    end if
  end if

  if (VELO == 1) then
    call DxRdVel(vel,natom)
    write(u6,'(5X,A,T55)') 'The initial velocities (bohr/au) are read in.'
  else if (VELO == 2) then
    call DxRdVel(vel,natom)
    do i=1,natom
      do j=1,3
        vel(3*(i-1)+j) = vel(3*(i-1)+j)/sqrt(Mass(i))
      end do
    end do
    write(u6,'(5X,A,T55)') 'The initial mass weighted velocities (bohr/au) are read in.'

  ! Maxwell-Boltzmann distribution
  else if (VELO == 3) then
    nFlag = 0
    val = Zero
    buffer = Zero

    write(u6,'(5X,A,T55)') 'The initial velocities (bohr/au) are taken'
    write(u6,'(5X,A,f9.2,A)') 'from a Boltzmann distribution at',TEMP,' kelvin'

    call getSeed(iseed)

    do i=1,natom
      arg = TEMP*Kb/Mass(i)
      Sigma = sqrt(arg)
      mean = Zero
      do j=1,3
        call RandomGauss(mean,Sigma,iseed,nflag,buffer,Val)
        vel(3*(i-1)+j) = Val

        !write(u6,'(5x,a,t55,es16.8)') 'Vel = ',Val

      end do
    end do
  else
    do i=1,3*natom
      vel(i) = Zero
    end do
    write(u6,'(5X,A,T55)') 'The initial velocities are set to zero.'
  end if
  caption = 'Velocities'
  call DxPtTableWithoutMassForce(caption,time,natom,atom,vel)

  ! Check if dynamics in reduced dimensionality
  if (POUT /= 0) then
    call project_out_vel(vel,natom)
  else if (PIN /= natom*3) then
    call project_in_vel(vel,natom)
    caption = 'Vel (red. dim.)'
    call DxPtTableWithoutMassForce(caption,time,natom,atom,vel)
  ! Dimensionality reduction applied on the initial velocity
  else if ((lRed) .and. (trim(RedDyn(2))=='force')) then
    ! xyz and force from RUNFILE
    call DxRdStnd(natom,atom,xyz,force)
    ! Write the file for reduced dimensionality with [DATA], [MASSES], [GEOM]
    call write_red_input(vel,xyz,natom)
    call PrgmTranslate('RED_INPUT',InFile,n)
    call PrgmTranslate('RED_OUTPUT',OutFile,n)
    command='python transformer.py '//trim(InFile)//' '//trim(Outfile)//' '// &
                               trim(RedDyn(1))//' vel '//trim(RedDyn(3))
    write(u6,*) command
    ! call execute_command_line('which python', wait=.TRUE., exitstat=status)
    ! call execute_command_line(command, wait=.TRUE., exitstat=status)
    call systemf('which python',status)
    call systemf(trim(command),status)

    call read_red_output(vel,natom)
  ! Dimensionality reduction applied on the initial velocity
  else if ((lRed) .and. (trim(RedDyn(2))=='geom')) then
    ! xyz and force from RUNFILE
    call DxRdStnd(natom,atom,xyz,force)
    ! Write the file for reduced dimensionality with [DATA], [MASSES], [GEOM]
    call write_red_input(vel,xyz,natom)
    call PrgmTranslate('RED_INPUT',InFile,n)
    call PrgmTranslate('RED_OUTPUT',OutFile,n)
    command='python transformer.py '//trim(InFile)//' '//trim(Outfile)//' '// &
                               trim(RedDyn(1))//' vel '//trim(RedDyn(3))
    write(u6,*) command
    ! call execute_command_line('which python', wait=.TRUE., exitstat=status)
    ! call execute_command_line(command, wait=.TRUE., exitstat=status)
    call systemf('which python',status)
    call systemf(trim(command),status)

    call read_red_output(vel,natom)
  end if
  if ((POUT /= 0) .or. (PIN /= natom*3) .or. ((lRed) .and. (trim(RedDyn(2))=='force'))) then
    caption = 'Vel (red. dim.)'
    call DxPtTableWithoutMassForce(caption,time,natom,atom,vel)
  else if ((POUT /= 0) .or. (PIN /= natom*3) .or. ((lRed) .and. (trim(RedDyn(2))=='geom'))) then
    call DxPtTableWithoutMassForce(caption,time,natom,atom,vel)
  end if

  ! Calculate the kinetic energy
  if (VELO > 0) then
    Ekin = Zero
    do i=1,natom
      do j=1,3
        Ekin = Ekin+Half*Mass(i)*(vel(3*(i-1)+j)**2)
      end do
    end do
  else
    Ekin = Zero
  end if
  write(u6,'(5x,a,6x,es19.12,1x,a)') 'Kinetic energy',Ekin,'a.u.'
  ! Save the velocities on RUNFILE
  call Put_Velocity(vel,3*natom)
  ! Save the total energy on RUNFILE if the total energy should be conserved.
  call Get_dScalar('Last Energy',Epot)
  Etot0 = Epot+Ekin
  call Put_dScalar('MD_Etot0',Etot0)
  call Put_dScalar('MD_Etot',Etot0)
# ifdef _HDF5_
  call mh5_put_dset(dyn_vel,vel)
  call mh5_put_dset(dyn_etot0,Etot0)
  call mh5_put_dset(dyn_etot,Etot0)
# endif
  call DxEnergies(time,Epot,Ekin,Etot0)
  write(u6,'(5x,a,8x,es19.12,1x,a)') 'Total Energy',Etot0,'a.u.'
  call mma_deallocate(atom)
  call mma_deallocate(Mass)
  call mma_deallocate(vel)
  call mma_deallocate(xyz)
  call mma_deallocate(force)
  if ((POUT /= 0) .or. (PIN /= natom*3)) call mma_deallocate(pcoo)
end if

! Execute the tasks

do iTask=1,mTasks

  if (Task(iTask) == VelVer) then

    if (Found) then

#     ifdef _DEBUGPRINT_
      write(u6,*) ' Dynamix calls VelVer_Second.'
#     endif
      call VelVer_Second(irc)
#     ifdef _DEBUGPRINT_
      write(u6,*) ' Dynamix back from VelVer_Second.'
#     endif

      ! Check for Hopping?

      lHop = .false.
      call qpg_iScalar('MaxHops',lHop)
      if (lHop) then
        call get_iScalar('MaxHops',maxHop)
        if (maxHop < 1) lHop = .false.
      end if
      if (lHop) then

        ! Run RASSI

        call Get_cArray('Relax Method',Method,8)
        if ((Method == 'CASPT2') .or. (Method == 'RASPT2')) then
          JOB1 = 'JOBMIX'
        else
          JOB1 = 'JOBIPH'
        end if
        call f_inquire('JOBAUTO',Exists)
        JOB2 = JOB1
        if (Exists) JOB2 = 'JOBAUTO'

        call StdIn_Name(StdIn)
        LuInput = IsFreeUnit(11)
        call Molcas_Open(LuInput,StdIn)
        write(LuInput,'(A)') '>ECHO OFF'
        write(LuInput,'(A)') '> export DYN_OLD_TRAP=$MOLCAS_TRAP'
        write(LuInput,'(A)') '> export MOLCAS_TRAP=ON'
        write(LuInput,'(A)') ' &RASSI'
        write(LuInput,'(A)') 'NrOfJobIphs'
        write(LuInput,'(A)') '  2 all'
        write(LuInput,'(A)') 'IphNames'
        write(LuInput,'(A)') '  '//trim(JOB1)
        write(LuInput,'(A)') '  '//trim(JOB2)
        write(LuInput,'(A)') 'HOP'
        write(LuInput,'(A)') 'EJOB'
        write(LuInput,'(A)') 'End of Input'
        if (JOB1 == 'JOBMIX') then
          write(LuInput,'(A)') '> copy $Project.JobMix JOBAUTO'
        else
          write(LuInput,'(A)') '> copy $Project.JobIph JOBAUTO'
        end if
        write(LuInput,'(A)') ' &DYNAMIX'
        write(LuInput,'(A)') 'VV_First'
        write(LuInput,'(A)') 'DT'
        write(LuInput,*) DT
        write(LuInput,'(A)') 'THERMO'
        write(LuInput,*) THERMO
        write(LuInput,'(A)') 'VELO'
        write(LuInput,*) VELO
        write(LuInput,'(A)') 'OUT'
        write(LuInput,*) POUT
        write(LuInput,'(A)') 'IN'
        write(LuInput,*) PIN
        if (lRed) then
          write(LuInput,'(A)') 'RED'
          write(LuInput,*) RedDyn
        endif
        write(LuInput,'(A)') 'End of Input'
        write(LuInput,'(A)') '> export MOLCAS_TRAP=$DYN_OLD_TRAP'
        write(LuInput,'(A)') '>ECHO ON'
        close(LuInput)
        call Finish(_RC_INVOKED_OTHER_MODULE_)
      else
#       ifdef _DEBUGPRINT_
        write(u6,*) ' Dynamix calls VelVer_First.'
#       endif
        call VelVer_First(irc)
      end if

#     ifdef _DEBUGPRINT_
      write(u6,*) ' Dynamix back from VelVer_First.'
#     endif
    else
#     ifdef _DEBUGPRINT_
      write(u6,*) ' Dynamix calls VelVer_First.'
#     endif

      call VelVer_First(irc)
#     ifdef _DEBUGPRINT_
      write(u6,*) ' Dynamix back from VelVer_First.'
#     endif
    end if
  else if (Task(iTask) == VV_First) then
    call VelVer_First(irc)

  else if (Task(iTask) == VV_Second) then
    call VelVer_Second(irc)

  else if (Task(iTask) == Verlet) then

    ! Check for Hopping?
    lHop = .false.
    call qpg_iScalar('MaxHops',lHop)
    if (lHop) then
      write(u6,*) 'HOP not implemented with Verlet. Please use VelVerlet.'
      call abend()
    end if

    if (Found) then
#   ifdef _DEBUGPRINT_
      write(u6,*) ' Dynamix calls Verlet propagation.'
#   endif
      call Verlet_propag(irc)
#   ifdef _DEBUGPRINT_
      write(u6,*) ' Dynamix back from Verlet propagation.'
#   endif
    else
! first step
      call Verlet_init(irc)
    end if

  else if (Task(iTask) == Gromacs) then
    call GROM(irc)

  else
    write(u6,*) 'Illegal task'
    call Abend()
  end if
end do

! Remove the GRADS file

call f_Inquire('GRADS',Found)
if (Found) then
  if (AixRm('GRADS') /= 0) call Abend()
end if

#ifdef _HDF5_
call mh5_close_file(dyn_fileid)
#endif

! If running in a DoWhile loop, we turn a successful
! return code into "continue loop", except on the
! last iteration

if ((IsStructure() == 1) .and. (irc == 0)) then
  MxItr = 0
  call get_environment_variable('MOLCAS_MAXITER',ENV)
  if (ENV /= '') read(ENV,*) MxItr
  Itr = 1
  call get_environment_variable('MOLCAS_ITER',ENV)
  if (ENV /= '') read(ENV,*) Itr
  if (Itr < MxItr) then
    iReturn = _RC_CONTINUE_LOOP_
  else
    iReturn = irc
  end if
else
  iReturn = irc
end if

end subroutine Dynamix
