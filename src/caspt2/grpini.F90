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
! Copyright (C) 2012, Per Ake Malmqvist                                *
!               2019, Stefano Battaglia                                *
!***********************************************************************

subroutine GRPINI(IGROUP,NGRP,JSTATE_OFF,HEFF,H0,U0,nState)
! 2012  PER-AKE MALMQVIST
! Multi-State and XMS initialization phase
! Purpose: For a selected set IGROUP, create a set of CMO coefficients
! and orbital energies which are to be used in common for the
! calculations belonging to this set. Also, change the CI arrays in this
! group such that they diagonalize the H0 matrix.
! The states in the group can be obtained from the ordered MSTATE array,
! for which a group offset JSTATE_OFF is passed in.

use CI_Lib_Info, only: CI_Lib_Space
use caspt2_qmc_interface, only: DoFCIQMC
use qcmaquis_interface, only: qcmaquis_interface_set_param
use PrintLevel, only: DEBUG, USUAL, VERBOSE
use caspt2_global, only: CMO, CMO_Internal, CMOPT2, DMIX, DREF, FIFA, FIMO, iPrGlb, LUONEM, NCMO, TORB, Weight
use caspt2_module, only: CIThr, CPUFMB, CPUGIN, CPUINT, DMRG, DoCumulant, HZERO, iAd1m, IEOF1M, IfChol, IfDW, IfsadRef, IfXMS, &
                         jState, mState, nConf, NoTri, TIOFMB, TIOGIN, TIOINT
use Rank0_Sync, only: Rank0_Bcast
use BLAS_wrappers, only: dgemm_
use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Zero, One
use Definitions, only: wp, iwp, u6

implicit none
integer(kind=iwp), intent(in) :: IGROUP, NGRP, JSTATE_OFF, nState
real(kind=wp), intent(inout) :: Heff(Nstate,Nstate), H0(Nstate,Nstate), U0(Nstate,Nstate)
integer(kind=iwp) :: I, iDisk, iState, J, K
! the CI state of the reference (CI_Lib_Info; iState counts the roots here)
real(kind=wp) :: CPE, CPTF0, CPTF10, CPU, CPU0, CPU1, TIO, TIO0, TIO1, TIOE, TIOTF0, TIOTF10
logical(kind=iwp) :: Initiate
character(len=27) :: STLNE2
real(kind=wp), allocatable :: CIRef(:,:), CIXMS(:), HONE(:)
integer(kind=iwp), parameter :: iState_CI = 1

! ----------------------------------------------------------------------
call TIMING(CPTF0,CPE,TIOTF0,TIOE)
! ----------------------------------------------------------------------
! Number of states in this group.
if (IPRGLB == DEBUG) then
  write(u6,*) ' Entered GRPINI.'
  write(u6,*) ' NSTATE=',NSTATE
  write(u6,*) ' The MSTATE array:'
  write(u6,'(1x,20I4)') (MSTATE(J),J=1,NSTATE)
  write(u6,*) ' IGROUP,NGRP=',IGROUP,NGRP
end if

if (NGRP == 0) then
  write(u6,*) ' Number of states in the (X)MS group is 0!'
  write(u6,*) ' This should never happen, aborting...'
  call ABEND()
end if

write(STLNE2,'(A,I0)') 'Initial phase for group ',IGROUP
call StatusLine('CASPT2: ',STLNE2)
if (IPRGLB >= USUAL) then
  write(u6,'(A)') repeat('*',80)
  write(u6,'(A,I3)') ' Multi-State initialization phase begins for group ',IGROUP
  write(u6,'(A)') repeat('-',80)
end if

! ----------------------------------------------------------------------

! Load the CASSCF naural orbital MO coefficients
call mma_allocate(CMO_Internal,NCMO,Label='CMO_Internal')
CMO => CMO_Internal

IDISK = IAD1M(1)
call ddafile(LUONEM,2,CMO,NCMO,IDISK)

! IEOF1M is the next free disk address on LUOneM
IEOF1M = IDISK

! Allocate memory for HONE, used exclusivly in MkFock.
! Since MkFock might be called several times with the same
! CMOs but different density matrices we controll the computation
! of the one- and two-electron integrals from the outside. This to
! remove redundant work.

call mma_allocate(HONE,NoTri,Label='HONE')
Initiate = .true.

! Loop over states, selecting those belonging to this group.
! For each such state, compute the Fock matrix in original MO basis,
! and then the zeroth-order Hamiltonian elements between states.

! Timer for Fock matrix build
call timing(CPU0,CPU,TIO0,TIO)
! Loop over all states in group
do J=1,Ngrp
  Jstate = J+JSTATE_OFF

  ! Copy the 1-RDM of Jstate from DMIX into DREF
  ! this might be obsolete if we remove sadref
  if (IFSADREF) then
    !! This DREF is used only for constructing the Fock in H0.
    !! DREF used in other places will be constructed in elsewhere
    !! (STINI).
    DREF(:) = Zero
    do K=1,Nstate
      DREF(:) = DREF(:)+Weight(K)*DMIX(:,K)
    end do
  else
    DREF(:) = DMIX(:,Jstate)
  end if

  ! Compute the Fock matrix in MO basis for state Jstate
  call MkFock(CMO,nCMO,FIMO,size(FIMO,kind=iwp),FIFA,size(FIFA,kind=iwp),DREF,size(DREF,kind=iwp),HONE,size(HONE,kind=iwp),Initiate)
  ! Parallel runs: rank 0's Fock matrices on all processes; they are diagonalized rank-locally later (H0,
  ! ORBCTL), and rank-local BLAS need not agree bitwise between processes
  call Rank0_Bcast(FIMO)
  call Rank0_Bcast(FIFA)

  ! NN.15, TODO:
  ! the following transformation are skipped in DMRG-CASPT2 run
  ! for the time, this will be fixed later to implement DMRG-MS-CASPT2
  if (DoCumulant .or. DoFCIQMC .or. DMRG) then
    call GPRINI_FINISH()
    return
  end if

  ! Loop over bra functions
  do I=1,Ngrp
    Istate = I+JSTATE_OFF
    ! Compute matrix element and put it into H0
    call FOPAB(FIFA,size(FIFA,kind=iwp),Istate,Jstate,H0(Istate,Jstate))
  end do

  if (IPRGLB >= VERBOSE) then
    ! In case of MS- and XDW-CASPT2 calculations, compute off-diagonal
    ! elements of the Fock matrix as a sanity check of the diagonal
    ! approximation within the generalized Bloch equation.
    if (IFDW .or. (.not. IFXMS)) then
      write(u6,*)
      write(u6,*) 'Fock matrix couplings'
      write(u6,*) '---------------------'
      write(u6,*)
      write(u6,'(10X,6X,A3,I4,A)') ' | ',MSTATE(Jstate),' >'
      do Istate=1,Nstate
        if (Istate /= Jstate) then
          ! Compute matrix element and print it out
          call FOPAB(FIFA,size(FIFA,kind=iwp),Istate,Jstate,H0(Istate,Jstate))
          write(u6,'(A3,I4,A3,F16.8)') ' < ',MSTATE(Istate),' | ',H0(Istate,Jstate)
          ! Then set it to zero because we are within the diagonal approximation
          H0(Istate,Jstate) = Zero
        else
          ! Just print out the already computed diagonal element
          write(u6,'(A3,I4,A3,F16.8)') ' < ',MSTATE(Istate),' | ',H0(Istate,Jstate)
        end if
      end do
      write(u6,*)
    end if
  end if

! End of long loop over Jstate
end do
! End timer Fock matrix build
call timing(CPU1,CPU,TIO1,TIO)
CPUFMB = CPU1-CPU0
TIOFMB = TIO1-TIO0

! In case of a XMS calculation, i.e. Ngrp > 1 and not DW, transform
! the CI arrays of this group of states to make the Fock matrix
! diagonal in the model space.
! Note that this is only done for XMS here. For XDW and RMS it is
! done in the xdwinit subroutine. This code duplication is silly,
! but we will get rid of it once we drop the groups of states
if ((Ngrp > 1) .and. IFXMS .and. (.not. IFDW) .and. (HZERO /= 'DYALL')) then

  ! In case of XMS-CASPT2, printout H0 in original basis
  if (IPRGLB >= USUAL) then
    write(u6,*)
    write(u6,*) ' H0 in the original model space basis:'
    call prettyprint(H0,Ngrp,Ngrp)
  end if
  ! Diagonalize H0 and save eigenvectors in U0
  call eigen(H0,U0,Ngrp)
  ! parallel runs: rank 0's eigenvectors on all processes (degenerate H0 eigenvalues are possible)
  call Rank0_Bcast(U0)

  ! Transform the Fock matrix in the new basis
  call transmat(H0,U0,Ngrp)
  if (IPRGLB >= USUAL) then
    write(u6,*) ' H0 eigenvectors:'
    call prettyprint(U0,Ngrp,Ngrp)
  end if
  if (IPRGLB >= DEBUG) then
    write(u6,*) ' H0 in the rotated model space basis:'
    call prettyprint(H0,Ngrp,Ngrp)
  end if

  ! As well as Heff
  call transmat(Heff,U0,Ngrp)
  if (IPRGLB >= VERBOSE) then
    write(u6,*) ' Heff[1] in the rotated model space basis:'
    call prettyprint(Heff,Ngrp,Ngrp)
  end if

  ! Mix the CI arrays according to the H0 eigenvectors. Assume we can
  ! put all the original ones in memory, but put the resulting vectors
  ! one by one in a buffer.
  if (IPRGLB >= VERBOSE) then
    write(u6,'(A)') ' The CASSCF states are now rotated according to the H0 eigenvectors'
    write(u6,*)
  end if

  call mma_allocate(CIref,Nconf,Ngrp,Label='CIRef')
  ! Load the CI arrays into memory
  do I=1,Ngrp
    call loadCI(CIref(:,I),I)
  end do

  call mma_allocate(CIXMS,Nconf,Label='CIXMS')
  do J=1,Ngrp
    ! Transform the states
    call dgemm_('N','N',Nconf,1,Ngrp,One,CIREF,Nconf,U0(:,J),Ngrp,Zero,CIXMS,Nconf)

    ! Write the rotated CI coefficients back into LUCIEX and REPLACE the
    ! original unrotated CASSCF states. Note that the original states
    ! are still available in the JobIph file
    call writeCI(CIXMS,J)

    if (IPRGLB >= VERBOSE) then
      write(u6,'(1x,a,i3)') ' The CI coefficients of rotated model state nr. ',MSTATE(J)
      call PRWF_CP2(CI_Lib_Space(iState_CI)%STSym,NCONF,CIXMS,CITHR)
    end if
  end do

  call mma_deallocate(CIREF)
  call mma_deallocate(CIXMS)

end if

call GPRINI_FINISH()

contains

subroutine GPRINI_FINISH()

  call mma_deallocate(HONE)
  ! We now know FIFA as expressed in initial RAS (natural) orbitals.
  ! Transform it to a new basis in which the non-diagonal couplings
  ! between subspaces (inactive, ras1, etc) are zero. As a by-product,
  ! the CI arrays will be transformed so they still represent the
  ! model functions, but using the new orbitals.
  ! Note that the matrices FIFA, FIMO, etc are transformed as well

  call ORBCTL(CMO,NCMO,TORB,size(TORB,kind=iwp),FIFA,size(FIFA,kind=iwp),FIMO,size(FIMO,kind=iwp))

  ! In subroutine stini, the individual RHS, etc, arrays will be computed
  ! for the states. If this is a true XMS calculation (Ngrp > 1) then
  ! there is one data set that is in common for these calculations,
  ! namely the transformed MO integrals (if conventional), or the
  ! transformed Cholesky vectors (if IfChol), so these are computed here

  call TIMING(CPU0,CPU,TIO0,TIO)

  ! TRACHO3 computes MO-transformed Cholesky vectors without computing
  ! Fock matrices
  ! TRACTL(nCMO,CMO,0) computes transformed 2-body MO integrals
  if (IfChol) then
    call TRACHO3(CMO,NCMO)
  else
    if (.not. DoFCIQMC) call TRACTL(nCMO,CMO,0)
  end if

  call TIMING(CPU1,CPU,TIO1,TIO)
  CPUINT = CPU1-CPU0
  TIOINT = TIO1-TIO0
  CMOPT2(:) = CMO(:)

  call mma_deallocate(CMO_Internal)
  nullify(CMO)

  if (DMRG) then
    !*******************************************************************
    ! load back two-electron integrals (pu|vx)
    !*******************************************************************
    ! Load the integrals in memory
    call read_integrals()

    ! set to compute 2-, 3- and 4-rdm
    call qcmaquis_interface_set_param('MEASURE[1rdm]','1')
    call qcmaquis_interface_set_param('MEASURE[2rdm]','1')
    call qcmaquis_interface_set_param('MEASURE[3rdm]','1')
    ! call qcmaquis_interface_set_param('MEASURE[4rdm]','1')
  end if
  ! --------------------------------------------------------------------
  call TIMING(CPTF10,CPE,TIOTF10,TIOE)
  CPUGIN = CPTF10-CPTF0
  TIOGIN = TIOTF10-TIOTF0
  ! --------------------------------------------------------------------

end subroutine GPRINI_FINISH

end subroutine GRPINI
