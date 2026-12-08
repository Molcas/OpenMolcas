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
! Copyright (C) 2017,2022, Quan Phung                                  *
!***********************************************************************

#include "compiler_features.h"
#ifdef _ENABLE_DICE_SHCI_

#include "macros.fh"

!> Dice interface (DICE=ON): RASSCF control, densities, input conversion
module Dice_Interface

use Dice_Data, only: dice_eps1, dice_eps2, dice_iter, dice_restart, dice_sampleN, dice_stoc, diceocc, Energy, ISPIN, ITER, lroots, &
                     NAC, NACPAR, NACPR2, NACTEL, NASH, nref_dice, NSYM, STSYM
use Constants, only: Zero, Ten, Half
use Definitions, only: wp, iwp, u6

implicit none
private

public :: DICE_DENSI_RASSCF, DiceCtl, molcas2dice

contains

! Main control file for DICE. Template from CheMPS2 interface.

subroutine DiceCtl(W1,TUVX,IFINAL,IRST)

# ifdef _MOLCAS_MPP_
  use MPI_Wrapper, only: MPI_COMM_WORLD
  use Para_Info, only: Is_Real_Par, King
  use Definitions, only: MPIInt
# endif
  use Index_Functions, only: nTri_Elem
  use stdalloc, only: mma_allocate, mma_deallocate

  real(kind=wp), intent(in) :: W1(*), TUVX(*)
  integer(kind=iwp), intent(in) :: IFINAL, IRST
  integer(kind=iwp) :: chemroot, iChMolpro(8), iErr, iOper(0:7), iOrb, iref_dice, iSigma, iSym, jOrb, LINSIZE, lSymMolpro, &
                       LUDICEIN, LUTOTE, nIrrep, NUM_TEI
  integer(kind=iwp), allocatable :: OrbSym(:)
# ifdef _MOLCAS_MPP_
  integer(kind=MPIInt) :: IERROR
# endif
  real(kind=wp) :: pt2ener
  logical(kind=iwp) :: Found
  character(len=150) :: imp1, imp2
  character(len=10) :: rootindex
  character(len=3) :: dice_nprocs, Label
  integer(kind=iwp), external :: AixRm, isFreeUnit

  unused_var(IFINAL)

  ! Quan: FIXME: Do we need this?
  ! Load symmetry info from RunFile
  iOper(:) = 0
  call Get_iScalar('NSYM',nIrrep)
  call Get_iArray('Symmetry operations',iOper,nIrrep)
  call Get_iScalar('Rotational Symmetry Number',iSigma)

  ! Get character table to convert MOLPRO symmetry format
  call MOLPRO_ChTab(nSym,Label,iChMolpro)

  ! Convert orbital symmetry into MOLPRO format
  call mma_allocate(OrbSym,NAC,label='OrbSym')
  iOrb = 1
  do iSym=1,nSym
    do jOrb=1,NASH(iSym)
      OrbSym(iOrb) = iChMolpro(iSym)
      iOrb = iOrb+1
    end do
  end do
  lSymMolpro = iChMolpro(stSym)

  !*********************
  !  WRITEOUT FCIDUMP  *
  !*********************

  LINSIZE = nTri_Elem(NAC)
  NUM_TEI = nTri_Elem(LINSIZE)
  call FCIDUMP_OUTPUT(NAC,NACTEL,ISPIN-1,lSymMolpro,OrbSym,Zero,W1,TUVX,LINSIZE,NUM_TEI)

  call mma_deallocate(OrbSym)
  ! Dice only reads FCIDUMP file
  call systemf('ln -sf FCIDUMP_CHEMPS2 FCIDUMP',iErr)

  !************************
  !  WRITEOUT INPUT FILE  *
  !************************
# ifdef _MOLCAS_MPP_
  if (KING() .or. (.not. Is_Real_Par())) then
# endif
    if (IRST == 0) then
      ! Cleanup dice.out.total
      imp1 = 'dice.out.total'
      call f_inquire(imp1,Found)
      if (Found) iErr = AixRm(imp1)
    end if
# ifdef _MOLCAS_MPP_
  end if
# endif

  write(u6,*) 'DICE> ITERATION : ',ITER
  LUDICEIN = isFreeUnit(30)
  call molcas_open(LUDICEIN,'input.dat')

  write(LUDICEIN,'(a4,i4)') 'nocc',NACTEL
  do iref_dice=1,nref_dice
    write(LUDICEIN,'(a)') trim(diceocc(iref_dice))
  end do
  write(LUDICEIN,'(a3)') 'end'
  write(LUDICEIN,'(a6,i3)') 'nroots',lroots
  write(LUDICEIN,*)
  write(LUDICEIN,'(a8)') 'schedule'
  write(LUDICEIN,'(a1,es12.5)') '0',dice_eps1*Ten
  write(LUDICEIN,'(a1,es12.5)') '3',dice_eps1*Ten
  write(LUDICEIN,'(a1,es12.5)') '6',dice_eps1
  write(LUDICEIN,'(a3)') 'end'
  write(LUDICEIN,'(a7,i6)') 'maxiter',dice_iter
  write(LUDICEIN,'(a5)') 'DoRDM'
  write(LUDICEIN,'(a8)') 'dE 1.e-8'
  write(LUDICEIN,*)
  write(LUDICEIN,'(a7,i6)') 'SampleN',dice_sampleN
  write(LUDICEIN,'(a8,es12.5)') 'epsilon2',dice_eps2
  write(LUDICEIN,'(a18)') 'targetError 8.0e-5'
  if ((IRST > 0) .or. dice_restart) write(LUDICEIN,'(a11)') 'fullrestart'

  if (.not. dice_stoc) then
    write(LUDICEIN,'(a13)') 'deterministic'
  else
    write(LUDICEIN,'(a13,es12.5)') 'epsilon2Large',dice_eps2*Ten
  end if

  close(LUDICEIN)

  !*****************************
  !  RUN DICE                  *
  !*****************************

# ifdef _MOLCAS_MPP_
  if (KING() .or. (.not. Is_Real_Par())) then
# endif
    call get_environment_variable('MOLCAS_DICE',dice_nprocs,status=ierr)
    if (ierr == 0) then
      imp2 = 'mpirun -np '//trim(adjustl(dice_nprocs))//' Dice >dice.out 2>dice.err'
    else
      imp2 = 'Dice >dice.out 2>dice.err'
    end if

    call systemf(imp2,iErr)
    if (iErr /= 0) write(u6,*) 'DICE> DICE ends abnormally, check calculation'
    call systemf('cat dice.out >> dice.out.total',iErr)
# ifdef _MOLCAS_MPP_
  end if

  if (Is_Real_Par()) call MPI_Barrier(MPI_COMM_WORLD,IERROR)

  if (Is_Real_Par() .and. (.not. KING())) then
    do chemroot=1,lroots
      write(rootindex,'(i2)') chemroot-1
      imp1 = 'ln -sf ../spatialRDM.'//trim(adjustl(rootindex))//'.'//trim(adjustl(rootindex))//'.txt .'
      call systemf(imp1,iErr)
    end do
    call systemf('ln -sf ../dice.out .',iErr)
  end if
# endif

  !*****************************
  !  EXTRACT ENERGY            *
  !*****************************

  !Always extract variational energy
  imp1 = 'variational.energy'
  call f_inquire(imp1,Found)
  if (Found) iErr = AixRm(imp1)
  do chemroot=1,lroots
    write(rootindex,'(i2)') chemroot+1
    imp1 = 'grep -i -A '//trim(adjustl(rootindex))// &
         ' "VARIATIONAL CALCULATION RESULT" dice.out | tail -n 1 | cut -c 6-25 >> variational.energy'
    call systemf(imp1,iErr)
  end do

  !Extract deterministic energy, ignoring stochastic energy
  imp1 = 'grep PTEnergy dice.out | grep -v "+/-" | cut -c 10- > deterministic.energy'
  call systemf(imp1,iErr)

  !Extract stochastic energy
  if (dice_stoc) then
    imp1 = 'grep +/- dice.out | cut -c 10- > stochastic.energy'
    call systemf(imp1,iErr)
  end if

  LUTOTE = isFreeUnit(30)
  call molcas_open(LUTOTE,'deterministic.energy')
  do chemroot=1,lroots
    read(LUTOTE,*) Energy(chemroot)
    write(u6,*) 'DICE> Deterministic PT2 Energy: ',Energy(chemroot)
  end do
  close(LUTOTE)

  if (dice_stoc) then
    call molcas_open(LUTOTE,'variational.energy')
    do chemroot=1,lroots
      read(LUTOTE,*) Energy(chemroot)
      write(u6,*) 'DICE> Variational Energy: ',Energy(chemroot)
    end do
    close(LUTOTE)

    call molcas_open(LUTOTE,'stochastic.energy')
    do chemroot=1,lroots
      read(LUTOTE,*) pt2ener
      write(u6,*) 'DICE> Stochastic PT2 Energy: ',pt2ener
    end do
    close(LUTOTE)
  end if

end subroutine DiceCtl

subroutine DICE_DENSI_RASSCF(jRoot,D,DS,PS,PA,PT)

  integer(kind=iwp), intent(in) :: jRoot
  real(kind=wp), intent(out) :: D(NACPAR), DS(NACPAR), PS(NACPR2), PA(NACPR2), PT(NAC,NAC,NAC,NAC)
  integer(kind=iwp) :: I, IJ_pack, IJKL_pack, J, K, L, LLIM
  real(kind=wp) :: D1sum

  D(:) = Zero
  DS(:) = Zero
  PS(:) = Zero
  PA(:) = Zero

  if (NACTEL <= 1) then
    write(u6,*) 'Dice does not allow 1 electron.'
    return
  end if

  call dice_load2pdm(NAC,PT,jRoot)
  IJ_pack = 1
  do J=1,NAC
    do I=1,J
      D1sum = Zero
      do K=1,NAC
        D1sum = D1sum+PT(K,K,I,J)
      end do
      D(IJ_pack) = D1sum/(NACTEL-1)
      IJ_pack = IJ_pack+1
    end do
  end do

  IJKL_pack = 0
  do I=1,NAC
    do J=1,I
      do K=1,I
        LLIM = K
        if (K == I) LLIM = J
        do L=1,LLIM
          IJKL_pack = IJKL_pack+1
          if (K == L) then
            PS(IJKL_pack) = Half*PT(L,K,J,I)
          else
            PS(IJKL_pack) = Half*(PT(L,K,J,I)+PT(K,L,J,I))
            PA(IJKL_pack) = Half*(PT(L,K,J,I)-PT(K,L,J,I))
          end if
        end do
      end do
    end do
  end do

end subroutine DICE_DENSI_RASSCF

! Load text file 2RDM generated by DICE
! Written by Quan Phung, Leuven, 2017
!                        Nagoya, 2022

subroutine dice_load2pdm(NAC,PT,CHEMROOT)

  integer(kind=iwp), intent(in) :: NAC, CHEMROOT
  real(kind=wp), intent(out) :: PT(NAC,NAC,NAC,NAC)
  integer(kind=iwp) :: idx1, idx2, idx3, idx4, ierr, lu, nact
  real(kind=wp) :: PTtemp
  logical(kind=iwp) :: irdm
  character(len=30) :: file_2rdm
  character(len=10) :: rootindex
  integer(kind=iwp), external :: isFreeUnit

  ! Check 2RDM file
  write(rootindex,'(i2)') chemroot-1
  file_2rdm = 'spatialRDM.'//trim(adjustl(rootindex))//'.'//trim(adjustl(rootindex))//'.txt'
  file_2rdm = trim(adjustl(file_2rdm))
  call f_inquire(file_2rdm,irdm)
  if (.not. irdm) then
    write(u6,'(1x,a15,i3,a16)') 'DICE> Root: ',CHEMROOT,' :: No 2RDM file'
    call abend()
  end if

  LU = isFreeUnit(40)
  call molcas_open(LU,file_2rdm)

  read(LU,*) nact
  if (nact /= NAC) then
    write(u6,*) 'DICE: DB> Wrong number of active orbitals'
    call abend()
  end if

  ! Dice ignores all elements smaller than 1.0e-15
  ! Read until EOF
  PT(:,:,:,:) = Zero
  do
    read(LU,*,iostat=ierr) idx1,idx2,idx3,idx4,PTtemp
    if (ierr /= 0) exit
    PT(idx1+1,idx3+1,idx4+1,idx2+1) = PTtemp
  end do

  close(LU)

end subroutine dice_load2pdm

! Subroutine to convert HFOC to Dice format
! Written by Quan Phung, Leuven, Apr 2018
!                        Nagoya, Oct 2022

subroutine molcas2dice(str)

  ! This supports up to about 100 active orbitals
  character(len=500), intent(inout) :: str
  integer(kind=iwp) :: i, idxOrb
  character(len=500) :: str2
  character(len=8) :: TempStr

  idxOrb = 0

  ! Convert DIOC to Dice format
  str2 = ''
  do i=1,len(str,kind=iwp)
    select case (str(i:i))
      case ('2')
        write(TempStr,'(2I4)') idxOrb,idxOrb+1
        str2 = adjustl(trim(str2))//' '//adjustl(trim(TempStr))
        idxOrb = idxOrb+2
      case ('u','a')
        write(TempStr,'(I4)') idxOrb
        str2 = adjustl(trim(str2))//' '//adjustl(trim(TempStr))
        idxOrb = idxOrb+2
      case ('d','b')
        write(TempStr,'(I4)') idxOrb
        str2 = adjustl(trim(str2))//' '//adjustl(trim(TempStr))
        idxOrb = idxOrb+2
      case (' ')
      ! do nothing
      case default
        idxOrb = idxOrb+2
    end select
  end do

  str = str2

end subroutine molcas2dice

end module Dice_Interface

#elif ! defined (EMPTY_FILES)

! Some compilers do not like empty files
#include "macros.fh"
dummy_empty_procedure(Dice_Interface)

#endif
