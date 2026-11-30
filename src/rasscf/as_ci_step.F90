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
! Copyright (C) Bjorn O. Roos                                          *
!               Per Ake Malmqvist                                      *
!               1991, Jeppe Olsen                                      *
!               1991,1996, Markus P. Fuelscher                         *
!               Naoki Nakatani                                         *
!               2026, Roland Lindh                                     *
!***********************************************************************
!  AS_CI_Step
!
!> @brief
!>   The CI step of RASSCF for any solver behind the AS_Solver interface
!>   (formerly CICtl and DMRGCtl).
!>
!> @details
!>   1. Build the active one-electron Hamiltonian FMO (::SGFCIN), using
!>      the density of the reaction-field root when a reaction field,
!>      KS-DFT or ESPF requires it.
!>   2. Hand the integrals to the solver and solve (RAS_Solver::Solver).
!>   3. Take the 1- and 2-RDMs of every state from the solver, save them
!>      on JOBIPH, the runfile and the HDF5 file, and form the averaged
!>      D, DS, P and PA.
!>   4. Follow the reaction-field root, if the solver can compare states.
!> Nothing here depends on which solver it is.
!***********************************************************************

#include "macros.fh"

module AS_CI_Step

use generic_CI, only: CI_solver_t
use Definitions, only: wp, iwp

implicit none
private

type, extends(CI_solver_t) :: AS_CI_Step_t
contains
  procedure :: run => AS_CI_Run
  procedure :: cleanup => AS_CI_Cleanup
end type AS_CI_Step_t

!> Calls of the solver in this calculation
integer(kind=iwp) :: nSolve = 0

public :: AS_CI_Step_t

contains

subroutine AS_CI_Run(this,actual_iter,ifinal,iroot,weight,CMO,DIAF,D1I_AO,D1A_AO,TUVX,F_IN,D1S_MO,DMAT,PSMAT,PAMAT)

  use RAS_Solver, only: Active_Fock, Last_Info, Problem, Solver, Solver_State_RDMs
  use AS_Solver, only: AS_Info_t
  use Orbital_Spaces, only: NASH, ntot, ntot1, ntot2
  use rasscf_global, only: CBLBM, CRVEC, Emy, Ener, ExFac, IADR15, iCIonly, IfCRPR, iOrbTyp, iPCMRoot, ITER, ITERCI, KSDFT, &
                           l_casdft, lRoots, n_Det, NAC, nAcPar, nAcpr2, nroots, RotMax, S
  use CI_Input, only: iDoGAS, ISPIN, NACTEL
  use CI_Lib_Info, only: CI_Lib_Space
  use DWSol, only: DWSolv
  use casvb_global, only: ifvb
  use rctfld_module, only: lRF
  use wadr, only: FMO
  use timers, only: TimeDens
  use PrintLevel, only: DEBUG, INSANE
  use output_ras, only: IPRLOC
  use rasscf_files, only: JOBIPH
# ifdef _HDF5_
  use mh5, only: mh5_put_dset
  use RASWfn, only: wfn_dens, wfn_dmrg_checkpoint, wfn_spindens
# endif
  use stdalloc, only: mma_allocate, mma_deallocate
  use Constants, only: Zero, One, Half
  use Definitions, only: u6

  class(AS_CI_Step_t), intent(in) :: this
  integer(kind=iwp), intent(in) :: actual_iter, ifinal, iroot(nroots)
  real(kind=wp), intent(in) :: weight(nroots), CMO(nTot2), DIAF(nTot), D1I_AO(nTot2)
  real(kind=wp), intent(inout) :: D1A_AO(nTot2), TUVX(nAcpr2), F_In(nTot1), D1S_MO(nAcPar)
  real(kind=wp), intent(out) :: DMAT(nAcpar), PSMAT(nAcpr2), PAMAT(nAcpr2)
  integer(kind=iwp) :: i, iPrLev, jDisk, jRoot, kRoot
  real(kind=wp) :: dum1, dum2, dum3, rdum(1), Scal, Time(2)
  logical(kind=iwp) :: Do_ESPF, Solved
  real(kind=wp), allocatable :: DStmp(:), Dtmp(:), Energy(:), P2MO(:), PAtmp(:), Ptmp(:), RCT(:), RCT_F(:), RCT_FS(:), RCT_S(:), &
                                TmpD1S(:), TmpDS(:)
# ifdef _HDF5_
  real(kind=wp), allocatable :: density_square(:,:)
  character(len=256), allocatable :: State_Files(:)
# endif
  type(AS_Info_t) :: Info
  integer(kind=iwp), parameter :: istate = 1

  IPRLEV = IPRLOC(3)
  if (IPRLEV >= DEBUG) write(u6,*) ' Entering the CI step (AS_CI_Run)'

  ! PAM 2017-05-23 Modify TUVX by adding a shift vector to TUVX, which has
  ! the effect of adding a scalar times a projector for doubly-occupied
  ! core states.
  if (IfCRPR) call MKPROJ(CRVEC,CMO,TUVX)

  ! set up flag 'IFRAS' for GAS option, which is set up in gugatcl originally.
  ! IFRAS = 0: This is a CAS calculation
  ! IFRAS = 1: This is a RAS calculation
  if (iDoGas .or. (CI_Lib_Space(istate)%IFRAS > 2)) call setsxci()
  if (IPRLEV > DEBUG) then
    write(u6,*)
    write(u6,*) ' Enter CI section'
    write(u6,*) ' ================'
    write(u6,*)
    write(u6,*) ' iteration count =',ITER
  end if

  S = Half*real(ISPIN-1,kind=wp)

  ! FMO: one-electron integrals in the active MO basis plus core interaction
  call mma_allocate(FMO,NACPAR,Label='FMO')
  call DecideOnESPF(Do_ESPF)

  if ((lRf .or. (KSDFT /= 'SCF') .or. Do_ESPF) .and. (IPCMROOT > 0)) then

    ! In case of a reaction field in combination with an average CAS
    ! select the potential of the appropriate state.

    jDisk = IADR15(3)
    do i=1,IPCMROOT-1
      call DDafile(JOBIPH,0,rdum,NACPAR,jDisk)
      call DDafile(JOBIPH,0,rdum,NACPAR,jDisk)
      call DDafile(JOBIPH,0,rdum,NACPR2,jDisk)
      call DDafile(JOBIPH,0,rdum,NACPR2,jDisk)
    end do

    call mma_allocate(RCT_F,NTOT2,Label='RCT_F')
    call mma_allocate(RCT_FS,NTOT2,Label='RCT_FS')

    if (DWSolv%DWZeta /= Zero) then
      call DWDens_RASSCF(CMO,D1A_AO,RCT_FS,IFINAL)
      call SGFCIN(CMO,FMO,F_IN,D1I_AO,D1A_AO,RCT_FS)
    else if (IFINAL == 0) then

      ! Use normal MOs: densities of the previous iteration from JOBIPH
      call mma_allocate(RCT,NACPAR,Label='RCT')
      call mma_allocate(P2MO,NACPR2,Label='P2MO')

      call DDafile(JOBIPH,2,RCT,NACPAR,jDisk)
      call Put_dArray('D1mo',RCT,NACPAR)
      if (NASH(1) /= NAC) call DBLOCK(RCT)
      call Get_D1A_RASSCF(CMO,RCT,RCT_F)

      if (NACTEL == 0) then
        RCT_FS(:) = Zero
      else
        call mma_allocate(RCT_S,NACPAR,Label='RCT_S')
        call DDafile(JOBIPH,2,RCT_S,NACPAR,jDisk)
        if (NASH(1) /= NAC) call DBLOCK(RCT_S)
        call Get_D1A_RASSCF(CMO,RCT_S,RCT_FS)
        call mma_deallocate(RCT_S)
      end if

      call DDafile(JOBIPH,2,P2MO,NACPR2,jDisk)
      call Put_dArray('P2mo',P2MO,NACPR2)

      call SGFCIN(CMO,FMO,F_IN,D1I_AO,RCT_F,RCT_FS)

      call mma_deallocate(P2MO)
      call mma_deallocate(RCT)

    else

      ! Here the pseudo-natural orbitals are in CMO and we need the
      ! densities of the selected state in this basis.
      call mma_allocate(Dtmp,NAC**2,Label='Dtmp')
      call mma_allocate(DStmp,NAC**2,Label='DStmp')
      call mma_allocate(Ptmp,NACPR2,Label='Ptmp')
      call mma_allocate(PAtmp,NACPR2,Label='PAtmp')
      call Solver_State_RDMs(IPCMROOT,Dtmp,DStmp,Ptmp,PAtmp)

      if ((ExFac /= One) .and. (.not. l_casdft)) call Mod_P2(Ptmp,NACPR2,Dtmp,NACPAR,DStmp,ExFac,n_Det)

      call Put_dArray('P2mo',Ptmp,NACPR2)
      call Put_dArray('D1mo',Dtmp,NACPAR)
      if (NASH(1) /= NAC) call DBLOCK(Dtmp)
      call Get_D1A_RASSCF(CMO,Dtmp,RCT_F)
      if (NASH(1) /= NAC) call DBLOCK(DStmp)
      call Get_D1A_RASSCF(CMO,DStmp,RCT_FS)

      call mma_deallocate(PAtmp)
      call mma_deallocate(Ptmp)
      call mma_deallocate(DStmp)
      call mma_deallocate(Dtmp)

      call SGFCIN(CMO,FMO,F_IN,D1I_AO,RCT_F,RCT_FS)

    end if
    call mma_deallocate(RCT_FS)
    call mma_deallocate(RCT_F)

  else

    ! Normal case: no reaction field, no ESP and no KS-DFT term
    if (IPRLEV >= DEBUG) call TRIPRT('DS input  ',' ',D1S_MO,NAC)
    call mma_allocate(TmpDS,NACPAR,Label='TmpDS')
    call mma_allocate(TmpD1S,NTOT2,Label='TmpD1S')
    TmpDS(:) = D1S_MO(:)
    if (NASH(1) /= NAC) call DBLOCK(TmpDS)
    call Get_D1A_RASSCF(CMO,TmpDS,TmpD1S)
    call mma_deallocate(TmpDS)

    call SGFCIN(CMO,FMO,F_IN,D1I_AO,D1A_AO,TmpD1S)
    call mma_deallocate(TmpD1S)

  end if

  ! The problem: integrals and state of the macro iteration
  call Set_Array(Problem%h1,FMO,'AS_h1')
  call Set_Array(Problem%g2,TUVX,'AS_g2')
  Problem%E_Core = Emy
  call mma_deallocate(Problem%Fock,safe='*')
  if (allocated(Active_Fock)) then
    call mma_allocate(Problem%Fock,size(Active_Fock,1),size(Active_Fock,2),Label='AS_Fock')
    Problem%Fock(:,:) = Active_Fock(:,:)
  end if
  Problem%Iteration = ITER
  Problem%Stage = IFINAL
  Problem%CI_Only = (iCIonly /= 0)
  Problem%Restart = (nSolve > 0)
  Problem%Canonical = (iOrbTyp == 2)
  Problem%Max_Rotation = RotMax
  Problem%Max_Gradient = CBLBM
  Problem%Need_Spin_Density = Problem%CI_Only .or. (IFINAL == 2)

  ! Solve: CASVB does its own (IfVB == 2) or uses its own solver (IfVB == 1)
  Solved = .false.
  if (IfVB == 1) then
    call cvbmn_rvb(max(ifinal,1))
    Solved = .true.
  else if (IfVB /= 2) then
    call mma_allocate(Energy,lRoots,Label='Energy')
    call Solver%solve(Problem,Energy,Info)
    nSolve = nSolve+1
    ENER(1:lRoots,ITER) = Energy(:)
    ITERCI = Info%nMicro
    Last_Info = Info
    call mma_deallocate(Energy)
    Solved = .true.
  end if

  if (Solved) then

    ! Density matrices of every state, saved on file and averaged
    !   Dtmp: one-body density, DStmp: one-body spin density,
    !   Ptmp: symmetric two-body density, PAtmp: antisymmetric two-body density

    call Timing(Time(1),dum1,dum2,dum3)
    DMAT(:) = Zero
    D1S_MO(:) = Zero
    PSMAT(:) = Zero
    PAMAT(:) = Zero
    call mma_allocate(Dtmp,NAC**2,Label='Dtmp')
    call mma_allocate(DStmp,NAC**2,Label='DStmp')
    call mma_allocate(Ptmp,NACPR2,Label='Ptmp')
    call mma_allocate(PAtmp,NACPR2,Label='PAtmp')
#   ifdef _HDF5_
    call mma_allocate(density_square,nac,nac)
#   endif

    jDisk = IADR15(3)
    do jRoot=1,lRoots
      call Solver_State_RDMs(jRoot,Dtmp,DStmp,Ptmp,PAtmp)

      if ((ExFac /= One) .and. (.not. l_casdft)) call Mod_P2(Ptmp,NACPR2,Dtmp,NACPAR,DStmp,ExFac,n_Det)

      ! update average density matrices
      Scal = Zero
      do kRoot=nRoots,1,-1
        if (iRoot(kRoot) == jRoot) then
          Scal = Weight(kRoot)
          exit
        end if
      end do

      DMAT(:) = DMAT(:)+Scal*Dtmp(1:NACPAR)
      D1S_MO(:) = D1S_MO(:)+Scal*DStmp(1:NACPAR)
      PSMAT(:) = PSMAT(:)+Scal*Ptmp(1:NACPR2)
      PAMAT(:) = PAMAT(:)+Scal*PAtmp(1:NACPR2)

      call Put_dArray('D1mo',Dtmp,NACPAR)
      call Put_dArray('P2mo',Ptmp,NACPR2)
      ! save density matrices on disk
      call DDafile(JOBIPH,1,Dtmp,NACPAR,jDisk)
      call DDafile(JOBIPH,1,DStmp,NACPAR,jDisk)
      call DDafile(JOBIPH,1,Ptmp,NACPR2,jDisk)
      call DDafile(JOBIPH,1,PAtmp,NACPR2,jDisk)
#     ifdef _HDF5_
      !SVC: store a single column instead of the whole array (which is for each root!)
      ! and for now don't bother with 2-electron active density matrices
      call square(Dtmp,density_square,1,nac,nac)
      call mh5_put_dset(wfn_dens,density_square,[nac,nac,1],[0,0,jRoot-1])
      call square(DStmp,density_square,1,nac,nac)
      call mh5_put_dset(wfn_spindens,density_square,[nac,nac,1],[0,0,jRoot-1])
#     endif
    end do

#   ifdef _HDF5_
    call mma_deallocate(density_square)
#   endif
    call mma_deallocate(PAtmp)
    call mma_deallocate(Ptmp)
    call mma_deallocate(DStmp)
    call mma_deallocate(Dtmp)

    if (IPRLEV >= INSANE) then
      call TRIPRT('Averaged one-body density matrix, D',' ',DMAT,NAC)
      call TRIPRT('Averaged one-body spin density matrix, DS',' ',D1S_MO,NAC)
      call TRIPRT('Averaged two-body density matrix, P',' ',PSMAT,NACPAR)
      call TRIPRT('Averaged antisymmetric two-body density matrix,PA',' ',PAMAT,NACPAR)
    end if
    call Put_dArray('D1mo',DMAT,NACPAR)
    if (lRf .and. (IPCMROOT <= 0)) call Put_dArray('P2mo',PSMAT,NACPR2)

    if (NASH(1) /= NAC) call DBLOCK(DMAT)
    call Timing(Time(2),dum1,dum2,dum3)
    TimeDens = TimeDens+Time(2)-Time(1)

    call Solver%finish_iteration(Problem)
    if (IfVB /= 1) then
#     ifdef _HDF5_
      ! Files that hold the states (e.g. MPS checkpoints), for later programs
      if (Solver%has_state_files()) then
        call mma_allocate(State_Files,lRoots,Label='State_Files')
        do jRoot=1,lRoots
          State_Files(jRoot) = Solver%state_file(jRoot)
        end do
        call mh5_put_dset(wfn_dmrg_checkpoint,State_Files)
        call mma_deallocate(State_Files)
      end if
#     endif
    end if

  end if
  ! CASVB (IfVB == 2) keeps using FMO and frees it in make_close_cvb
  if (IfVB /= 2) call mma_deallocate(FMO,safe='*')

  call Follow_RF_Root(IFINAL)

  ! Not used here
  unused_var(this)
  unused_var(actual_iter)
  unused_var(DIAF)

end subroutine AS_CI_Run

!> For RF calculations make sure that we are following the correct root.
!>
!> The overlap between the wave functions of different macro iterations
!> is used, if the solver can compute it. This criterion strictly only
!> holds if the orbitals do not change in between, so it is only trusted
!> when RotMax is below an empirical threshold. If CISElect is used,
!> roots are traced regardless of the orbital rotation, following the
!> root given by CIRF.
subroutine Follow_RF_Root(IFINAL)

  use RAS_Solver, only: Solver
  use input_ras, only: Key
  use rasscf_global, only: iCIRFRoot, iPCMRoot, iRoot, lRoots, RotMax
  use rctfld_module, only: lRF
  use DWSol, only: DWSol_root
  use Constants, only: Zero, Half
  use Definitions, only: u6

  integer(kind=iwp), intent(in) :: IFINAL
  integer(kind=iwp) :: i, jPCMRoot
  real(kind=wp) :: qMax, rMax
  logical(kind=iwp) :: Exists

  if (lRF .and. Key('CISE') .and. Key('CIRF') .and. (IPCMROOT > 0)) then
    JPCMROOT = IPCMROOT
    IPCMROOT = IROOT(ICIRFROOT)
    call Put_iScalar('RF CASSCF root',IPCMROOT)
    if (JPCMROOT /= IPCMROOT) write(u6,'(1X,A,I3,A,I3)') 'RF Root has flipped from ',JPCMROOT,' to ',IPCMROOT
  else if (lRF .and. (IPCMROOT > 0)) then
    call Qpg_iScalar('RF CASSCF root',Exists)
    if (.not. Exists) then
      ! We are here since we are using the default values.
      call Put_iScalar('RF CASSCF root',IPCMROOT)
      call Put_iScalar('RF0CASSCF root',IPCMROOT)
    end if

    JPCMROOT = IPCMROOT
    if ((iFinal /= 2) .and. ((abs(RotMax) < 1.0e-3_wp) .or. Key('CISE'))) then
      if (Solver%has_reference()) then
        rMax = Zero
        do i=1,lRoots
          qMax = Solver%reference_overlap(i)
          if ((qMax > rMax) .and. (qMax > Half)) then
            rMax = qMax
            JPCMROOT = i
          end if
        end do
      end if
    end if

    if (JPCMROOT /= IPCMROOT) then
      write(u6,*) ' RF Root has flipped from ',IPCMROOT,' to ',JPCMROOT
      IPCMROOT = JPCMROOT
      call Put_iScalar('RF CASSCF root',IPCMROOT)
    end if

    call Solver%store_reference(IPCMROOT)
  end if

  ! Update W_SOLV
  if (lRF .and. (IPCMROOT > 0)) call DWSol_root(IPCMROOT,IROOT)

end subroutine Follow_RF_Root

subroutine AS_CI_Cleanup(this)
  class(AS_CI_Step_t), intent(inout) :: this
  nSolve = 0
  unused_var(this)
end subroutine AS_CI_Cleanup

!> A = B with A (re)allocated (mma) to the size of B
subroutine Set_Array(A,B,Label)
  use stdalloc, only: mma_allocate, mma_deallocate
  real(kind=wp), allocatable, intent(inout) :: A(:)
  real(kind=wp), intent(in) :: B(:)
  character(len=*), intent(in) :: Label
  if (allocated(A)) then
    if (size(A) /= size(B)) call mma_deallocate(A)
  end if
  if (.not. allocated(A)) call mma_allocate(A,size(B),Label=Label)
  A(:) = B(:)
end subroutine Set_Array

end module AS_CI_Step
