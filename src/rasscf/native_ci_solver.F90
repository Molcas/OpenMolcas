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
!               2026, Roland Lindh                                     *
!***********************************************************************
!  Native_CI_Solver
!
!> @brief
!>   The CI of OpenMolcas itself (Davidson through the CI library: SGUGA,
!>   Lucia, GAS; CASVB) behind the AS_Solver interface.
!>
!> @details
!> This solver is part of RASSCF: its CI vectors live on JOBIPH, where
!> RASSCF transforms them when the orbitals rotate (TraCI) and prints
!> them. At the final stage the states may be rotated (XMS, CMS, ROST)
!> before the densities are taken, and the CI vectors are reordered to
!> split-graph order and printed (finish_iteration).
!***********************************************************************

#include "macros.fh"

module Native_CI_Solver

use AS_Solver, only: AS_Info_t, AS_Problem_t, AS_Solver_t
use rasscf_global, only: CMSStartMat, ENER, IADR15, ICIONLY, ICMSP, iRotPsi, ITER, ITERCI, IXMSP, lRoots, NAC, NACPR2, NCONF, PrwThr
use rasscf_files, only: JOBIPH
use output_ras, only: IPRLOC
use CI_Input, only: iDoGAS, ISPIN, NACTEL, STSYM
use wadr, only: CMO, FA, FI, FMO, TUVX
use PrintLevel, only: DEBUG, USUAL
use CI_Lib, only: CI_Lib_Dens, CI_Lib_Diag, CI_Lib_Sigma
use Para_Info, only: nProcs
use BLAS_wrappers, only: ddot_
use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Zero, One
use Definitions, only: wp, iwp, u6

implicit none
private

type, extends(AS_Solver_t) :: Native_CI_solver_t
  !> Disk address and number of the next CI vector on JOBIPH
  integer(kind=iwp) :: iDisk_Next = 0, iState_Next = 0
  !> Reference CI vector of the reaction-field root
  real(kind=wp), allocatable :: RF(:)
  !> Saved state (save_state): the CI vectors of all lRoots roots as on
  !> JOBIPH at IADR15(4), nConf x lRoots; freed by finalize
  real(kind=wp), allocatable :: Saved_CI(:,:)
contains
  procedure :: setup => Native_Setup
  procedure :: solve => Native_Solve
  procedure :: state_rdms => Native_State_RDMs
  procedure :: has_ci_vectors => Yes
  procedure :: follows_orbital_rotation => Yes
  procedure :: has_reference => Native_Has_Reference
  procedure :: reference_overlap => Native_Reference_Overlap
  procedure :: store_reference => Native_Store_Reference
  procedure :: finish_iteration => Native_Finish_Iteration
  procedure :: save_state => Native_Save_State
  procedure :: restore_state => Native_Restore_State
  procedure :: finalize => Native_Finalize
  procedure :: ci_length => Native_CI_Length
  procedure :: ci_no_access => Native_CI_No_Access
  procedure :: get_ci_vector => Native_Get_CI_Vector
  procedure :: put_ci_vector => Native_Put_CI_Vector
  procedure :: ci_sigma => Native_CI_Sigma
  procedure :: ci_hdiag => Native_CI_HDiag
  procedure :: ci_transition_rdms => Native_CI_Transition_RDMs
end type Native_CI_solver_t

!> The CI space of the CI library (RASSCF has one)
integer(kind=iwp), parameter :: iSpace = 1

public :: Native_CI_solver_t

contains

subroutine Native_Setup(this,Problem,Options,iRc)
  class(Native_CI_solver_t), intent(inout) :: this
  type(AS_Problem_t), intent(in) :: Problem
  character(len=*), intent(in) :: Options(:)
  integer(kind=iwp), intent(out) :: iRc
  iRc = 0
  if (size(Options,kind=iwp) > 0) then
    write(u6,'(1X,A)') 'The CI of RASSCF takes no RGINput options'
    iRc = 1
  end if
  this%iState_Next = 0
  unused_var(Problem)
end subroutine Native_Setup

subroutine Native_Solve(this,Problem,Energy,Info)
  use CMS, only: CMSGiveOpt, iCMSOpt
  class(Native_CI_solver_t), intent(inout) :: this
  type(AS_Problem_t), intent(in) :: Problem
  real(kind=wp), intent(out) :: Energy(:)
  type(AS_Info_t), intent(out) :: Info
  logical(kind=iwp) :: Do_Rotate

  ! Davidson diagonalization (energies in ENER, iterations in ITERCI)
  ! with the integrals of the problem (h1: FMO, g2: TUVX layout)
  call DavCtl(size(Problem%h1,kind=iwp),Problem%h1,size(Problem%g2,kind=iwp),Problem%g2,Problem%Stage)

  ! At the final stage: rotate the states if requested
  if (Problem%Stage == 2) then
    if (IXMSP == 1) call XMSRot(CMO,FI,FA)
    if (ICMSP == 1) then
      if (trim(CMSStartMat) == 'XMS') call XMSRot(CMO,FI,FA)
      if (.not. CMSGiveOpt) then
        if (lRoots == 2) iCMSOpt = 2
        if (lRoots >= 3) iCMSOpt = 1
      end if
      if (iCMSOpt == 1) then
        call CMSOpt(TUVX)
      else if (iCMSOpt == 2) then
        call CMSRot(TUVX)
      end if
    end if
    Do_Rotate = .false.
    if (IRotPsi == 1) call f_inquire('ROT_VEC',Do_Rotate)
    if (Do_Rotate) then
      call RotState()
    else
      if (IRotPsi == 1) write(u6,'(6X,A)') 'Do_Rotate.txt is not found. MCSCF states will not be rotated'
    end if
  end if

  Energy(1:lRoots) = ENER(1:lRoots,ITER)
  Info%nMicro = ITERCI
  Info%Summary = ''
  this%iState_Next = 0
end subroutine Native_Solve

!> Densities of state iState from its CI vector on JOBIPH
subroutine Native_State_RDMs(this,iState,D,DS,P,PA)
  use RAS_CI_Dens, only: RAS_PDMs
  use sxci, only: IDXSX
  use CI_Lib_Info, only: CI_Lib_Space
  class(Native_CI_solver_t), intent(inout) :: this
  integer(kind=iwp), intent(in) :: iState
  real(kind=wp), intent(inout) :: D(:), DS(:), P(:), PA(:)
  real(kind=wp) :: rdum(1)
  real(kind=wp), allocatable :: CIVec(:)

  call mma_allocate(CIVEC,NCONF,Label='CIVEC')
  if (NACTEL == 0) then
    CIVEC(1) = One
  else
    ! Position at vector iState (the vectors are usually read in order)
    if ((this%iState_Next < 1) .or. (this%iState_Next > iState)) then
      this%iDisk_Next = IADR15(4)
      this%iState_Next = 1
    end if
    do while (this%iState_Next < iState)
      call DDafile(JOBIPH,0,rdum,nConf,this%iDisk_Next)
      this%iState_Next = this%iState_Next+1
    end do
    call DDafile(JOBIPH,2,CIVEC,nConf,this%iDisk_Next)
    this%iState_Next = this%iState_Next+1
  end if
  if (IPRLOC(3) >= DEBUG) call DVcPrt('CI-Vec in CI step',' ',CIVEC,nConf)
  if (NAC >= 1) then
    if (NACTEL == 0) then
      ! the empty active space: no density (NACTEL is the number of active
      ! electrons of the state, CI_Lib_Space(iSpace)%nActEl, which DAVCTL tests)
      D(1:NAC**2) = Zero
      DS(1:NAC**2) = Zero
      P(1:NACPR2) = Zero
      PA(1:NACPR2) = Zero
    else
      call RAS_PDMs(CIVEC,size(CIVEC,kind=iwp),D=D(1:NAC**2),SD=DS(1:NAC**2),P=P(1:NACPR2),PA=PA(1:NACPR2),nD=NAC**2,nP=NACPR2)
    end if
  end if
  if ((CI_Lib_Space(iSpace)%IFRAS > 2) .or. iDoGAS) call CISX(IDXSX,D,DS,P,PA)
  call mma_deallocate(CIVEC)
end subroutine Native_State_RDMs

function Yes(this) result(Res)
  class(Native_CI_solver_t), intent(in) :: this
  logical(kind=iwp) :: Res
  Res = .true.
  unused_var(this)
end function Yes

!> The reference is the CI vector of the RF root of an earlier iteration
!> (or calculation), kept on the runfile
function Native_Has_Reference(this) result(Has)
  class(Native_CI_solver_t), intent(inout) :: this
  logical(kind=iwp) :: Has
  integer(kind=iwp) :: mConf
  mConf = 0
  call Qpg_dArray('RF CASSCF Vector',Has,mConf)
  Has = Has .and. (mConf == nConf)
  if (.not. Has) return
  call mma_deallocate(this%RF,safe='*')
  call mma_allocate(this%RF,nConf,Label='RF')
  call Get_dArray('RF CASSCF Vector',this%RF,nConf)
  Has = sqrt(DDot_(nConf,this%RF,1,this%RF,1)) > 1.0e-10_wp
end function Native_Has_Reference

function Native_Reference_Overlap(this,iState) result(q)
  class(Native_CI_solver_t), intent(inout) :: this
  integer(kind=iwp), intent(in) :: iState
  real(kind=wp) :: q
  integer(kind=iwp) :: i, jDisk
  real(kind=wp) :: rdum(1)
  real(kind=wp), allocatable :: Temp(:)
  jDisk = IADR15(4)
  do i=1,iState-1
    call DDafile(JOBIPH,0,rdum,nConf,jDisk)
  end do
  call mma_allocate(Temp,nConf,Label='Temp')
  call DDafile(JOBIPH,2,Temp,nConf,jDisk)
  q = abs(DDot_(nConf,Temp,1,this%RF,1))
  call mma_deallocate(Temp)
end function Native_Reference_Overlap

subroutine Native_Store_Reference(this,iState)
  class(Native_CI_solver_t), intent(inout) :: this
  integer(kind=iwp), intent(in) :: iState
  integer(kind=iwp) :: i, jDisk
  real(kind=wp) :: rdum(1)
  call mma_deallocate(this%RF,safe='*')
  call mma_allocate(this%RF,nConf,Label='RF')
  jDisk = IADR15(4)
  do i=1,iState-1
    call DDafile(JOBIPH,0,rdum,nConf,jDisk)
  end do
  call DDafile(JOBIPH,2,this%RF,nConf,jDisk)
  call Put_dArray('RF CASSCF Vector',this%RF,nConf)
end subroutine Native_Store_Reference

!> Keep a copy of the CI vectors of all roots (JOBIPH, IADR15(4)): the next
!> CI step starts from them (DavCtl reads its start vectors there)
function Native_Save_State(this) result(Done)
  class(Native_CI_solver_t), intent(inout) :: this
  logical(kind=iwp) :: Done
  integer(kind=iwp) :: i, jDisk
  call mma_deallocate(this%Saved_CI,safe='*')
  call mma_allocate(this%Saved_CI,nConf,lRoots,Label='Saved_CI')
  jDisk = IADR15(4)
  do i=1,lRoots
    call DDafile(JOBIPH,2,this%Saved_CI(:,i),nConf,jDisk)
  end do
  Done = .true.
end function Native_Save_State

!> Write the saved CI vectors back to JOBIPH (the copy is kept)
function Native_Restore_State(this) result(Done)
  class(Native_CI_solver_t), intent(inout) :: this
  logical(kind=iwp) :: Done
  integer(kind=iwp) :: i, jDisk
  Done = allocated(this%Saved_CI)
  if (.not. Done) return
  Done = (size(this%Saved_CI,1,kind=iwp) == nConf) .and. (size(this%Saved_CI,2,kind=iwp) == lRoots)
  if (.not. Done) return
  jDisk = IADR15(4)
  do i=1,lRoots
    call DDafile(JOBIPH,1,this%Saved_CI(:,i),nConf,jDisk)
  end do
end function Native_Restore_State

!> At the end of the calculation: free the saved state
subroutine Native_Finalize(this,Problem)
  class(Native_CI_solver_t), intent(inout) :: this
  type(AS_Problem_t), intent(in) :: Problem
  call mma_deallocate(this%Saved_CI,safe='*')
  call mma_deallocate(this%RF,safe='*')
  unused_var(Problem)
end subroutine Native_Finalize

!> CI operations (AS_Solver): the CSF vectors of the lRoots roots on JOBIPH
!> (IADR15(4), one after the other), in the basis of the CI library; one
!> process only (each process keeps its own JOBIPH copy: not covered yet),
!> else 0 = no access
function Native_CI_Length(this) result(n)
  class(Native_CI_solver_t), intent(in) :: this
  integer(kind=iwp) :: n
  n = 0
  if (nProcs == 1) n = NCONF
  unused_var(this)
end function Native_CI_Length

!> Why there is no access (ci_length = 0)
function Native_CI_No_Access(this) result(Why)
  class(Native_CI_solver_t), intent(in) :: this
  character(len=80) :: Why
  Why = ''
  if (nProcs > 1) Why = 'the CI operations of the native CI solver are not available in parallel runs'
  unused_var(this)
end function Native_CI_No_Access

!> The CI vector of root iState from JOBIPH
function Native_Get_CI_Vector(this,iState,c) result(Done)
  class(Native_CI_solver_t), intent(inout) :: this
  integer(kind=iwp), intent(in) :: iState
  real(kind=wp), intent(out) :: c(:)
  logical(kind=iwp) :: Done
  integer(kind=iwp) :: jDisk
  Done = Native_CI_Access(this,iState,size(c,kind=iwp),jDisk)
  if (Done) call DDafile(JOBIPH,2,c,NCONF,jDisk)
end function Native_Get_CI_Vector

!> c becomes the CI vector of root iState on JOBIPH (the start vector of the next CI)
function Native_Put_CI_Vector(this,iState,c) result(Done)
  class(Native_CI_solver_t), intent(inout) :: this
  integer(kind=iwp), intent(in) :: iState
  real(kind=wp), intent(in) :: c(:)
  logical(kind=iwp) :: Done
  integer(kind=iwp) :: jDisk
  real(kind=wp), allocatable :: Buf(:)
  Done = Native_CI_Access(this,iState,size(c,kind=iwp),jDisk)
  if (.not. Done) return
  ! DDafile takes an intent(inout) buffer: a copy keeps c intent(in)
  call mma_allocate(Buf,NCONF,Label='PutCI_Buf')
  Buf(:) = c(:)
  call DDafile(JOBIPH,1,Buf,NCONF,jDisk)
  call mma_deallocate(Buf)
end function Native_Put_CI_Vector

!> Access check for root iState with a vector of length n, and the disk
!> address of that root on JOBIPH (the roots before it skipped)
function Native_CI_Access(this,iState,n,jDisk) result(Ok)
  class(Native_CI_solver_t), intent(in) :: this
  integer(kind=iwp), intent(in) :: iState, n
  integer(kind=iwp), intent(out) :: jDisk
  logical(kind=iwp) :: Ok
  integer(kind=iwp) :: i
  real(kind=wp) :: Dum(1)
  jDisk = IADR15(4)
  Ok = (this%ci_length() > 0) .and. (n == NCONF) .and. (iState >= 1) .and. (iState <= lRoots)
  if (.not. Ok) return
  do i=1,iState-1
    call DDafile(JOBIPH,0,Dum,NCONF,jDisk)
  end do
end function Native_CI_Access

!> s = H c with the operator (h1, g2) in the layout of Problem%h1/g2: the
!> sigma vector of the CI library (CI_Lib_Sigma, as David5 computes it)
function Native_CI_Sigma(this,h1,g2,c,s) result(Done)
  class(Native_CI_solver_t), intent(inout) :: this
  real(kind=wp), intent(in) :: h1(:), g2(:), c(:)
  real(kind=wp), intent(out) :: s(:)
  logical(kind=iwp) :: Done
  integer(kind=iwp), parameter :: iCI = 1
  Done = (this%ci_length() > 0) .and. (size(c,kind=iwp) == NCONF) .and. (size(s,kind=iwp) == NCONF)
  if (.not. Done) return
  call CI_Lib_Sigma(iCI,0,STSYM,STSYM,.false.,.true.,size(h1,kind=iwp),h1,size(g2,kind=iwp),g2,NCONF,c,NCONF,s)
end function Native_CI_Sigma

!> The diagonal of the operator (h1, g2): the configuration average DavCtl
!> preconditions with (CI_Lib_Diag)
function Native_CI_HDiag(this,h1,g2,d) result(Done)
  use CI_Lib_Defs, only: CI_Diag_Cnf_Avg
  class(Native_CI_solver_t), intent(inout) :: this
  real(kind=wp), intent(in) :: h1(:), g2(:)
  real(kind=wp), intent(out) :: d(:)
  logical(kind=iwp) :: Done
  integer(kind=iwp), parameter :: iCI = 1
  Done = (this%ci_length() > 0) .and. (size(d,kind=iwp) == NCONF)
  if (.not. Done) return
  call CI_Lib_Diag(iCI,CI_Diag_Cnf_Avg,STSYM,size(h1,kind=iwp),h1,size(g2,kind=iwp),g2,Zero,NCONF,d)
end function Native_CI_HDiag

!> Transition densities <L|E_tu|R> and <L|E_tu E_vx - delta_uv E_tx|R> (CI_Lib_Dens, square layout)
function Native_CI_Transition_RDMs(this,L,R,D,P) result(Done)
  class(Native_CI_solver_t), intent(inout) :: this
  real(kind=wp), intent(in) :: L(:), R(:)
  real(kind=wp), intent(out) :: D(:), P(:)
  logical(kind=iwp) :: Done
  integer(kind=iwp), parameter :: iCI = 1
  Done = (this%ci_length() > 0) .and. (size(L,kind=iwp) == NCONF) .and. (size(R,kind=iwp) == NCONF) .and. &
         (size(D,kind=iwp) >= NAC**2) .and. (size(P,kind=iwp) >= ((NAC**2)*(NAC**2+1))/2)
  if (.not. Done) return
  call CI_Lib_Dens(iCI,2,0,STSYM,STSYM,NCONF,L,NCONF,R,size(D,kind=iwp),D,size(P,kind=iwp),P)
end function Native_CI_Transition_RDMs

!> At the final stage reorder the CI vectors to the split-graph GUGA
!> conventions, save and print them.
subroutine Native_Finish_Iteration(this,Problem)
  use input_ras, only: Key
  use Orbital_Spaces, only: NISH
  use CI_Lib_States, only: CI_PrWF
  use CI_Lib_Core, only: CI_Lib_Basis_To_File
# ifdef _HDF5_
  use mh5, only: mh5_put_dset
  use RASWfn, only: wfn_cicoef
# endif
  use Shannon_Monitor, only: CISha, EntBrief, EntNO, ShanMode, USha
  use Orbital_Entropy_Mod, only: Orbital_Entropy
  class(Native_CI_solver_t), intent(inout) :: this
  type(AS_Problem_t), intent(in) :: Problem
  integer(kind=iwp) :: i, iDisk, iPrLev, jDisk, LuVecDet
  character(len=128) :: filename
  real(kind=wp), allocatable :: CIV(:)
  integer(kind=iwp), external :: IsFreeUnit

  this%iState_Next = 0
  if ((Problem%Stage /= 2) .or. (NAC <= 0)) return
  IPRLEV = IPRLOC(3)
  if (IPRLEV >= USUAL) then
    write(u6,*)
    write(u6,'(6X,A)') repeat('*',120)
    write(u6,'(54X,A)') 'Wave function printout:'
    write(u6,'(23X,A)') 'occupation of active orbitals, and spin coupling of open shells (u,d: Spin up or down)'
    write(u6,'(6X,A)') repeat('*',120)
    write(u6,*)
    write(u6,'(6x,A)') 'Note: transformation to natural orbitals'
    write(u6,'(6x,A)') 'has been made, which may change the order of the CSFs.'
  end if
  call mma_allocate(CIV,nConf,Label='CIV')
  iDisk = IADR15(4)
  LuVecDet = 0
  do i=1,lRoots
    jDisk = iDisk
    ! load back one CI vector at the time
    call DDafile(JOBIPH,2,CIV,nConf,iDisk)
    if (IPRLEV >= DEBUG) call DVcPrt('CI-Vec in CI step, last cycle',' ',CIV,nConf)
    ! CITRuncation: truncated CI test in the orbitals of the final CI (natural orbitals,
    ! or the input orbitals for CIONLY), in the basis of the CI library
    if (Key('CITR') .and. (lRoots == 1)) then
      if (ICIONLY /= 0) then
        call Shannon_Trunc(iSpace,STSYM,nConf,CIV,size(FMO,kind=iwp),FMO,size(TUVX,kind=iwp),TUVX,'input orbitals (CIONLY)')
      else
        call Shannon_Trunc(iSpace,STSYM,nConf,CIV,size(FMO,kind=iwp),FMO,size(TUVX,kind=iwp),TUVX, &
                           'natural orbitals of the final CI')
      end if
    end if
    ! to the split-graph order of the files
    call CI_Lib_Basis_To_File(iSpace,STSYM,nConf,CIV)
    ! the phase in this common order, the same for all CI back ends
    call VecPhase(CIV,nConf)

    ! save reordered CI vector on disk (also for GAS: the split-graph order
    ! of the GAS graph)
    call DDafile(JOBIPH,1,CIV,nConf,jDisk)
#   ifdef _HDF5_
    call mh5_put_dset(wfn_cicoef,CIV(1:nConf),[nconf,1],[0,i-1])
#   endif
    ! printout of the wave function
    if (IPRLEV >= USUAL) then
      write(u6,*)
      write(u6,'(6X,A,F6.2,A,I3)') 'printout of CI-coefficients larger than',PRWTHR,' for root',i
      write(u6,'(6X,A,F15.6)') 'energy=',ENER(I,ITER)
      if (Key('PRSD')) then
        ! Define filename to write GronOR vecdet files (tps/cdg 20210430)
        write(filename,'(a7,i0)') 'VECDET.',i
        LuVecDet = IsFreeUnit(39)
        call Molcas_open(LuVecDet,filename)
        write(LuVecDet,'(8i4)') nish
      end if
      call CI_PrWF(iSpace,STSYM,PRWTHR,iSpin,CIV,nConf,Key('PRSD'),LUVECDET)
      ! Close GronOR vecdet file (tps/cdg 20210430)
      if (Key('PRSD')) close(LuVecDet)
    end if
    ! SHANnon: orbital entropies, total quantum information and the rotation of
    ! the active orbitals to the most compact CSF expansion (ShaOrb)
    if (Key('SHAN')) then
      EntBrief = (ShanMode /= 0)
      EntNO = .true.
      call Orbital_Entropy(iSpace,STSYM,CIV,nConf,i)
      EntNO = .false.
      EntBrief = .false.
      if (lRoots == 1) then
        call Shannon_Optimize(iSpace,STSYM,CIV,nConf,CMO)
        if (Key('CITR') .and. allocated(CISha)) then
          call Shannon_Trunc_Rot(iSpace,STSYM,nConf,CISha,NAC,USha,size(FMO,kind=iwp),FMO,size(TUVX,kind=iwp),TUVX)
          call mma_deallocate(CISha)
          call mma_deallocate(USha)
        end if
      else if (i == 1) then
        write(u6,'(6X,A)') 'SHANnon: the orbital optimization (ShaOrb) is done for a single root only.'
      end if
    end if
  end do
  call mma_deallocate(CIV)
end subroutine Native_Finish_Iteration

end module Native_CI_Solver
