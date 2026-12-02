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
! Copyright (C) 2026, Roland Lindh                                     *
!***********************************************************************

module Schur_Solver
! Exact elimination of the BJAI excitations (case H = cases 12,13) from the CASPT2 equations by a Schur
! complement (UDL partitioning, P.-A. Malmqvist), keyword SCHUr. Used for the amplitude equation (PCG) and for
! the lambda equation of the analytic gradients (PCG_RES); the PCG iterations are in PCG_Iterate.
!
! With R = cases 1-11, H = cases 12,13 and B = -RHS: in the SR basis the HH block of (H0-E0) is diagonal,
! D_H (orbital-energy denominators, including real, imaginary and sigma-p shifts), and
!
!   S X_R = B_R - H_RH D_H^-1 B_H,     S = H_RR - H_RH D_H^-1 H_HR
!   X_H   = D_H^-1 (B_H - H_HR X_R)
!
! S is symmetric positive definite if H0-E0 is, so the reduced system is solved by the same PCG with the
! preconditioner D_R^-1. After the back substitution the H part of the residual vanishes, so the residual norm
! of the reduced system is that of the full system and the convergence threshold keeps its meaning.
! S is never formed: S*p costs one sigma operation (Schur_Sigma).
!
! Vectors (EQSOLV names; no vectors beyond those of the standard PCG):
!   iVecX   solution; R part from the iterations, H part from the back substitution
!   iVecR   residual; its H part holds Y_H = D_H^-1 B_H during the iterations and is zero at the end
!   iVecC   search direction (R part only)
!   iVecC2  S*p and preconditioned residual (R part); its H part is the scratch for H_HR*p when the in-core
!           scratch (Sigma_Passes, Sgm_HCore_*) does not fit in memory
! Between Schur_Setup and Schur_Finish the vector utilities PSCAVEC, PLCVEC, POVLVEC, PRESDIA and PSGMDIA
! are restricted to cases 1-11 (EQSOLV iVecCaseLo, iVecCaseHi), so the iterations never touch case H.
!
! Direct case H (keyword HDIRect, energies; DirectH, decided by Schur_DirectH_Begin before the RHS is
! formed): case H is never stored on disk. Its right-hand side b_H goes from RHSALL2 into the in-core scratch
! and is kept in a second in-core copy (lgBH); after the iterations the scratch holds x_H. The vector
! utilities stay restricted to cases 1-11 until Schur_DirectH_End, and the case-H parts of the energy, the
! norm and the variational energy are formed in memory (Schur_H_Dots), with the identity
! H_HR x_R = -(b_H + D_H x_H) (D_H with the shifts) for the coupling term of the variational energy.
! Case H on disk is then never written (EQSOLV HOnDisk = .false.), and RHS_READ aborts on any read of it.
! Schur_DirectH_End reports CASPT2_HDIRECT (Add_Info) = 1 and the number of case-H blocks read or written on
! disk in between, which must be 0.
! Multi-state couplings (MCCTL, after Schur_DirectH_End of the ket state): case H has no active indices, so
! its transition density between two reference states is their overlap OVL, and case H enters an element of
! the effective Hamiltonian only as OVL*(b_H.x_H). OVL vanishes for orthonormal (also XMS/RMS-rotated) roots
! (HCOUP_BLK skips the term below 1e-12), but the term must stay for overlaps that do not vanish;
! Schur_DirectH_End therefore keeps b_H.x_H per block for HCOUP (Schur_H_Coup_Dot).
!
! Single-state analytic gradients with direct case H (DirectH_Grad): x_H is kept in a third in-core copy
! (lgXH) after the amplitude equation. The lambda equation is set up in memory (Schur_Lambda_RHS) and solved
! with the same Schur solver; afterwards the in-core scratch holds lambda_H. The gradient code reads case H
! through RHS_READ as before: for the vectors registered here (Schur_H_Read) the block is copied from memory
! instead of the disk. DENS forms T + lambda/2 in memory (Schur_H_Add_Lambda). Direct case H then lasts until
! the end of DENS (Schur_DirectH_End is called by CASPT2 after the properties of the state).
!
! Properties of an energy calculation (PROP, also with DENS; DirectH_Keep without DirectH_Grad): x_H is kept in
! lgXH in the same way, and the density code reads it through RHS_READ. The exact density (DENS) uses the
! copies of the vectors on LUSOLV (PCOLLVEC), which then have no case H; MKWWOPH takes it from memory.
! LUSOLV holds no case H when it is in memory; MKWWOPH is its only case-H reader.
!
! Multi-state gradients (two passes, CASPT2 and GradLoop): the first pass is an energy run with direct case H
! that also requires memory for the three copies of the second pass, so that both passes are direct or both
! use the disk. Its amplitudes are saved on LUGRAD without case H (SavGradParams, flag EQSOLV HNotSaved).
! The second pass reads x_R back, regenerates x_H = -D_H^-1 (b_H + H_HR x_R) after the RHS (Schur_XH_Regen,
! the same operations as the back substitution) and continues as a single-state gradient, with the
! multi-state terms of CASPT2_Res (Schur_H_Scale) and DENS (Schur_H_MS_Lambda) applied in memory; MS_STRANS
! adds nothing to case H, and DerHeffX takes b_H.x_H (Schur_H_Coup_Dot). If the second pass cannot keep
! case H in memory after all (e.g. a later CASPT2 call for another root or a NAC with less memory), it stops.
! Nonadiabatic couplings (NAC) use the same two passes; their CSF term zeroes a vector (DENS), registered as a
! zero case-H source, whose case H is otherwise only touched by MS_STRANS.

use EQSOLV, only: HNotSaved, HOnDisk, iCaseH1, iCaseH2, iCaseRL, IDBMAT, iRHS, iVecC, iVecC2, iVecCaseHi, iVecCaseLo, iVecR, iVecX
use INPUTDATA, only: Input
use caspt2_global, only: iPrGlb, LUSBT
use caspt2_module, only: CPUSGM, MxCase, nASup, nCases, nInDep, nISup, nSym, TIOSGM
use Sigma_Passes, only: HInCore, iVecHCore, Sgm_Fock_Free, Sgm_Fock_Setup, Sgm_HCore_Alloc, Sgm_HCore_Block, Sgm_HCore_Free, &
                        Sgm_HCore_Resdia, Sgm_HCore_Zero, Sgm_Init, Sgm_Lower, Sgm_Sigma, Sgm_Upper
use Vec_Backup, only: BackupVecs
use IO_Stamp_Mod, only: IO_Stamp, nHTotal
use PrintLevel, only: DEBUG, TERSE, USUAL
use stdalloc, only: mma_allocate, mma_deallocate, mma_maxDBLE
use Constants, only: Zero, One, Two
use Definitions, only: wp, iwp, u6

implicit none
private

! Selectors of Schur_H_Dots and Schur_H_Copy
integer(kind=iwp), parameter, public :: HDot_BX = 1, HDot_XX = 2, HDot_XDX = 3, HVec_B = 1, HVec_X = 2
! Source of a case-H block in memory (Schur_H_Read, Schur_H_Src): none (a read aborts), x_H (lgXH), the in-core
! scratch (lambda_H), zero (the vector was zeroed, RHS_ZERO)
integer(kind=iwp), parameter, public :: HSrc_None = 0, HSrc_X = 1, HSrc_Lambda = 2, HSrc_Zero = 3
! Highest vector number on LURHS
integer(kind=iwp), parameter :: MxVec = 8
! HDIRect needs DirectH_MemFactor x |H| reals per in-core copy of case H (two for energies, three for
! gradients), leaving at least half of the memory for the rest (RHS construction, sigma)
integer(kind=iwp), parameter :: DirectH_MemFactor = 2
! Size of one real number in GB, and the factor for a percentage
real(kind=wp), parameter :: GB_per_Real = 8.0e-9_wp, Percent = 100.0_wp

! Handles (RHS_ALLO) of the in-core copies of b_H and (gradients) x_H with DirectH; 0 for empty blocks
integer(kind=iwp) :: lgBH(8,iCaseH1:iCaseH2) = 0, lgXH(8,iCaseH1:iCaseH2) = 0
! Case-H source in memory of each vector (HSrc_*), used by Schur_H_Read
integer(kind=iwp) :: HSrc(MxVec) = HSrc_None
! Case-H blocks read or written on disk (IO_Stamp_Mod nHTotal) at Schur_DirectH_Begin
integer(kind=iwp) :: nHTotal0 = 0
! HDotBX: with DirectH for an energy, kept by Schur_DirectH_End for the multi-state couplings (HCOUP), b_H.x_H per
! block; HDotWW: in parallel runs, for the exact density (TRDTMP), the case-H term of MKWWOPH per block, formed by all
! processes (Schur_H_WW_Prepare), since MKWWOPH runs on the master process only
real(kind=wp) :: HDotBX(8,iCaseH1:iCaseH2) = Zero, HDotWW(8,iCaseH1:iCaseH2) = Zero
! Whether HDotBX and HDotWW are set (until the next Schur_DirectH_Begin)
logical(kind=iwp) :: HDotBX_Set = .false., HDotWW_Set = .false.
! Direct case H is active (set by Schur_DirectH_Begin, reset by Schur_DirectH_End); DirectH_Grad: also for the
! analytic gradient of the state; DirectH_Keep: x_H is kept (lgXH) until after the properties of the state, for a
! gradient or for properties (PROP), and Schur_DirectH_End is called by CASPT2 after PRPCTL
logical(kind=iwp), protected :: DirectH = .false., DirectH_Grad = .false., DirectH_Keep = .false.

public :: DirectH, DirectH_Grad, DirectH_Keep, Schur_Diag, Schur_DirectH_Begin, Schur_DirectH_End, Schur_Finish, &
          Schur_H_Add_Lambda, Schur_H_Copy, Schur_H_Coup_Dot, Schur_H_Dots, Schur_H_Handle, Schur_H_MS_Lambda, Schur_H_Read, &
          Schur_H_Scale, Schur_H_Src, Schur_H_WW_Dot, Schur_H_WW_Prepare, Schur_Lambda_RHS, Schur_Setup, Schur_Sigma, Schur_XH_Regen

contains

subroutine Schur_Setup(IVECT)
  ! Set up the reduced system: iVecR := B in all cases, then Y_H = D_H^-1 B_H in its H part and the reduced
  ! right-hand side B'_R = B_R - H_RH Y_H in its R part; start vector iVecX_R := D_R^-1 B'_R. Allocates the
  ! in-core H scratch if it fits, and leaves the vector utilities restricted to cases 1-11.
  ! IVECT  in  scratch vector of the solver (its H part is the H_HR*p scratch if that is not in core)

  ! With DirectH, b_H is taken from the in-core scratch (RHSALL2) and copied to lgBH; Y_H stays in memory.

  integer(kind=iwp), intent(in) :: IVECT
  real(kind=wp) :: OVLAPS(0:8,0:MxCase)

  call Schur_Print_Sizes()
  if (DirectH) then
    call SetRange(1,iCaseRL)
    call PLCVEC(-One,Zero,iRHS,iVecR)
    call Copy_H(lgBH,.true.)
    call Sgm_HCore_Resdia(-One)
    call Schur_RHS(iVecR,iVecHCore)
  else
    call SetRange(1,MxCase)
    call PLCVEC(-One,Zero,iRHS,iVecR)
    call SetRange(iCaseH1,iCaseH2)
    call PRESDIA(iVecR,iVecR,OVLAPS)
    call Schur_RHS(iVecR,iVecR)
  end if
  call IO_Stamp('Schur setup')

  if (.not. DirectH) call Sgm_HCore_Alloc(Input%SchurDisk)
  if (iPrGlb >= USUAL) then
    if (HInCore) then
      write(u6,'(1x,a,f10.3,a)') '  Scratch for H_HR*p kept in memory:     ', &
                                 real(Case_Size(iCaseH1,iCaseH2),kind=wp)*GB_per_Real,' GB'
    else
      write(u6,'(1x,a,i0,a)') '  Scratch for H_HR*p in the H part of vector ',IVECT,' (on disk)'
    end if
  end if

  call SetRange(1,iCaseRL)
  call PRESDIA(iVecR,iVecX,OVLAPS)

end subroutine Schur_Setup

subroutine Schur_Finish(IVECT,Lambda)
  ! End of the Schur solver: free the in-core scratch; back substitution X_H = Y_H - D_H^-1 H_HR X_R; set the
  ! H part of the residual to its exact value, zero; restore the vector utilities to all cases. At print
  ! level DEBUG, also compute the residual norm of the full, unreduced system as a check.
  ! With DirectH: x_H = -D_H^-1 (b_H + H_HR x_R) in the in-core scratch, from the copy of b_H; nothing of case H
  ! on disk, the scratch is kept (Schur_DirectH_End frees it) and the utilities stay restricted to cases 1-11.
  ! With DirectH_Grad, x_H of the amplitude equation is copied to lgXH, and the case-H blocks of iVecX, iVecC
  ! and iVecC2 are read from there (case H is identical in all representations); after the lambda equation
  ! those of iVecX (the vector receiving lambda) are read from the scratch.
  ! IVECT   in  scratch vector of the solver
  ! Lambda  in  the lambda equation was solved

  integer(kind=iwp), intent(in) :: IVECT
  logical(kind=iwp), intent(in) :: Lambda
  real(kind=wp) :: OVLAPS(0:8,0:MxCase)

  if (DirectH) then
    call IO_Stamp('Schur iterations')
    call Copy_H(lgBH,.false.)
    call Schur_HR(iVecX,iVecHCore,.false.)
    call Sgm_HCore_Resdia(-One)
    call Direct_Solution(Lambda)
    call IO_Stamp('Schur back substitution')
    if (iPrGlb >= DEBUG) write(u6,'(1x,a)') 'Schur solver: no check of the full residual with HDIRect'
    return
  end if

  call Sgm_HCore_Free()
  call IO_Stamp('Schur iterations')

  call Schur_HR(iVecX,IVECT,.true.)
  call SetRange(iCaseH1,iCaseH2)
  call PRESDIA(IVECT,IVECT,OVLAPS)
  call PLCVEC(One,Zero,iVecR,iVecX)
  call PLCVEC(-One,One,IVECT,iVecX)
  call PLCVEC(Zero,Zero,iVecR,iVecR)
  call SetRange(1,MxCase)
  call IO_Stamp('Schur back substitution')

  if (iPrGlb >= DEBUG) then
    call PLCVEC(-One,Zero,iRHS,iVecR)
    call SIGMA_CASPT2(-One,One,iVecX,iVecR)
    call POVLVEC(iVecR,iVecR,OVLAPS)
    write(u6,'(1x,a,es12.4)') 'Schur solver: residual norm of the full system',sqrt(OVLAPS(0,0))
  end if

end subroutine Schur_Finish

subroutine Direct_Solution(Lambda)
  ! With DirectH, once the in-core scratch holds the solution x_H (or lambda_H): with DirectH_Keep, keep x_H in
  ! lgXH and register it as case H of iVecX, iVecC and iVecC2, or after the lambda equation register lambda_H as
  ! case H of iVecX and free lgBH (the lambda right-hand side).
  ! Lambda  in  the lambda equation was solved

  logical(kind=iwp), intent(in) :: Lambda

  if (.not. DirectH_Keep) return
  if (Lambda) then
    call Schur_H_Src(iVecX,HSrc_Lambda)
    ! b_H (here the lambda right-hand side) is not needed any more
    call Free_H(lgBH)
  else
    call Copy_H(lgXH,.true.)
    call Schur_H_Src(iVecX,HSrc_X)
    call Schur_H_Src(iVecC,HSrc_X)
    call Schur_H_Src(iVecC2,HSrc_X)
  end if

end subroutine Direct_Solution

subroutine Schur_Diag(Lambda)
  ! With DirectH and MAXIter 0 (PCG_Iterate: the diagonal approximation X = D^-1 (-RHS), no Schur solver): the
  ! case-H part in memory, x_H = -D_H^-1 b_H with b_H (RHSALL2, or the lambda right-hand side) in the in-core
  ! scratch, element by element as PSCAVEC(-One) and PRESDIA; b_H is kept in lgBH. Then as Schur_Finish. (With
  ! MAXIter 0, H0 is its diagonal also in the sigma operations, see Sgm_Sigma and Schur_Sigma.)
  ! Lambda  in  the lambda equation is solved

  logical(kind=iwp), intent(in) :: Lambda

  if (.not. DirectH) return
  call Copy_H(lgBH,.true.)
  call Sgm_HCore_Resdia(-One)
  call Direct_Solution(Lambda)
  call IO_Stamp('Diagonal approximation, case H in memory')

end subroutine Schur_Diag

subroutine Schur_Sigma(IVEC,JVEC,RROnly)
  ! JVEC_R := S IVEC_R, S = H_RR - H_RH D_H^-1 H_HR, in one sweep over the couplings, i.e. at the cost of one
  ! SIGMA_CASPT2: the diagonal; the upper pass (R -> R into JVEC, R -> H into the H scratch, whose old content
  ! is not read); one lower pass with the R sources from IVEC and the H sources from the scratch, multiplied
  ! in memory by -D_H^-1. The scratch is in core if allocated, else the H part of JVEC: case H is then
  ! written once and read once. The H parts of IVEC and JVEC are otherwise not referenced.
  ! With RROnly, JVEC_R := H_RR IVEC_R instead (no case H at all, the in-core scratch is not touched; used for
  ! the variational energy with DirectH).
  ! IVEC    in  vector p (SR basis)
  ! JVEC    in  vector receiving S*p (SR basis); IVEC and JVEC must differ
  ! RROnly  in  optional: only the RR block of H0-E0

  use caspt2_module, only: MaxIt

  integer(kind=iwp), intent(in) :: IVEC, JVEC
  logical(kind=iwp), intent(in), optional :: RROnly
  real(kind=wp) :: CPU, CPU0, CPU1, TIO, TIO0, TIO1
  logical(kind=iwp) :: OnlyRR
  real(kind=wp), allocatable :: VecKeep(:)

  OnlyRR = .false.
  if (present(RROnly)) OnlyRR = RROnly

  call Sgm_Init()
  call SetRange(1,iCaseRL)
  call PSGMDIA(One,Zero,IVEC,JVEC)
  ! MAXIter 0 (diagonal CASPT2): H0 is its diagonal, as in Sgm_Sigma
  if (MaxIt == 0) return
  call BackupVecs(1,IVEC,VecKeep)
  call PTRTOC(0,IVEC,IVEC)
  call PTRTOC(1,JVEC,JVEC)
  call Sgm_Fock_Setup()
  call TIMING(CPU0,CPU,TIO0,TIO)
  if (OnlyRR) then
    call Sgm_Upper(One,IVEC,JVEC,1,iCaseRL,JVEC)
    call Sgm_Lower(One,IVEC,JVEC,1,iCaseRL)
  else if (HInCore) then
    call Sgm_HCore_Zero()
    call Sgm_Upper(One,IVEC,JVEC,1,MxCase,iVecHCore)
    call Sgm_HCore_Resdia(-One)
    call Sgm_Lower(One,IVEC,JVEC,1,MxCase,iVecHCore)
  else
    ! Upper pass: R -> R into JVEC, and JVEC_H := H_HR IVEC_R
    call Sgm_Upper(One,IVEC,JVEC,1,MxCase,JVEC,ZEROH=.true.)
    ! Lower pass: JVEC_R += H_RR IVEC_R - H_RH D_H^-1 JVEC_H (case H is identical in all representations)
    call Sgm_Lower(One,IVEC,JVEC,1,MxCase,JVEC,-One,RESH=.true.)
  end if
  call TIMING(CPU1,CPU,TIO1,TIO)
  call Sgm_Fock_Free()
  call PTRTOSR(1,IVEC,IVEC)
  call BackupVecs(2,IVEC,VecKeep)
  call PTRTOSR(0,JVEC,JVEC)
  CPUSGM = CPUSGM+(CPU1-CPU0)
  TIOSGM = TIOSGM+(TIO1-TIO0)

end subroutine Schur_Sigma

subroutine Schur_HR(IVEC,JVEC,ZeroH)
  ! JVEC_H := JVEC_H + H_HR IVEC_R (with ZeroH: JVEC_H := H_HR IVEC_R): the R -> H coupling pass, used for the
  ! back substitution and for the regeneration of x_H. JVEC = iVecHCore selects the in-core case-H scratch
  ! (Sigma_Passes). The R part of JVEC is not referenced.
  ! IVEC   in  vector with x_R (SR basis); unchanged on exit
  ! JVEC   in  target vector (or iVecHCore)
  ! ZeroH  in  set the H part of the target to zero first

  integer(kind=iwp), intent(in) :: IVEC, JVEC
  logical(kind=iwp), intent(in) :: ZeroH
  real(kind=wp) :: CPU, CPU0, CPU1, TIO, TIO0, TIO1
  real(kind=wp), allocatable :: VecKeep(:)

  call Sgm_Init()
  call SetRange(1,iCaseRL)
  call BackupVecs(1,IVEC,VecKeep)
  call PTRTOC(0,IVEC,IVEC)
  if (ZeroH) then
    if (JVEC == iVecHCore) then
      call Sgm_HCore_Zero()
    else
      call SetRange(iCaseH1,iCaseH2)
      call PLCVEC(Zero,Zero,JVEC,JVEC)
    end if
  end if
  call Sgm_Fock_Setup()
  call TIMING(CPU0,CPU,TIO0,TIO)
  call Sgm_Upper(One,IVEC,JVEC,iCaseH1,iCaseH2,JVEC)
  call TIMING(CPU1,CPU,TIO1,TIO)
  call Sgm_Fock_Free()
  call SetRange(1,iCaseRL)
  call PTRTOSR(1,IVEC,IVEC)
  call BackupVecs(2,IVEC,VecKeep)
  CPUSGM = CPUSGM+(CPU1-CPU0)
  TIOSGM = TIOSGM+(TIO1-TIO0)

end subroutine Schur_HR

subroutine Schur_DirectH_Begin()
  ! Decide whether case H is handled directly (keyword HDIRect, sets DirectH) and if so prepare it; called by
  ! EQCTL2 before the right-hand side is formed. Direct case H needs SCHUr (any integrals and any parallel RHS
  ! builder: the RHS of case H is formed in memory by RHSALL2, RHSALL2_STRIPED, RHSOD or MKRHSH), an energy (also
  ! with densities and properties), an analytic gradient or nonadiabatic couplings, and memory for two (gradients,
  ! also both passes of a multi-state gradient, and properties: three) copies of case H; otherwise the standard
  ! storage is used and a message says why. In the second
  ! pass of a multi-state gradient (iStpGrd = 2) it is direct exactly if the first pass did not save x_H
  ! (EQSOLV HNotSaved); if it cannot be, it stops. With DirectH the in-core case-H scratch (zeroed, for b_H)
  ! and the copy lgBH (gradients: also lgXH) are allocated, and the vector utilities are restricted to
  ! cases 1-11.

# ifdef _MOLCAS_MPP_
  use Para_Info, only: Is_Real_Par, nProcs
# endif
  use caspt2_global, only: do_grad, iStpGrd, nStpGrd
  use caspt2_module, only: HZERO, IFPROP, MaxIt
  use SC_NEVPT2, only: do_FIC

  integer(kind=iwp) :: iCase, iSym, MaxMem, NCopy, NH, NHr
  real(kind=wp) :: NoFit(1)
  logical(kind=iwp) :: GradRun, Keep
  character(len=80) :: Why

  DirectH = .false.
  DirectH_Grad = .false.
  DirectH_Keep = .false.
  HOnDisk = .true.
  HSrc(:) = HSrc_None
  HDotBX_Set = .false.
  HDotWW_Set = .false.
  ! Second pass of a multi-state gradient: direct exactly if the first pass was (also in a later CASPT2 call
  ! that reads the saved first pass back)
  if (iStpGrd == 2) then
    if (.not. HNotSaved) return
  else if (.not. Input%SchurDirectH) then
    return
  end if
  ! (the first pass of a multi-state gradient runs with do_grad false)
  GradRun = do_grad .or. (nStpGrd == 2)
  ! x_H is kept until after the properties
  Keep = do_grad .or. IFPROP
  Why = ''
  if (.not. Input%SchurDirectH) then
    Why = 'HDIRect is not given'
  else if (.not. Input%Schur) then
    Why = 'needs SCHUr'
  else if (Input%SchurDisk) then
    Why = 'not with SCHDisk'
  else if ((HZERO == 'DYALL') .or. (.not. do_FIC)) then
    ! PC-/SC-NEVPT2 never runs the Schur solver (MAXIter is set to 0 with the Dyall H0, see PROCINP_CASPT2)
    Why = 'not with PC-/SC-NEVPT2 (no Schur solver: MAXIter is 0 with the Dyall H0)'
  end if
  if (Why == '') then
    NH = Case_Size(iCaseH1,iCaseH2)
    NCopy = 2
    if (GradRun .or. Keep) NCopy = 3
    ! Share of one process (the blocks are global arrays distributed by columns); all processes take the same
    ! decision
    NHr = NH
#   ifdef _MOLCAS_MPP_
    if (Is_Real_Par()) NHr = (NH+nProcs-1)/nProcs
#   endif
    call mma_maxDBLE(MaxMem)
    NoFit(1) = Zero
    if (DirectH_MemFactor*NCopy*NHr > MaxMem) NoFit(1) = One
#   ifdef _MOLCAS_MPP_
    if (Is_Real_Par()) call GADGOP(NoFit,1,'max')
#   endif
    if (NoFit(1) > Zero) then
      write(Why,'(a,i0,a)') 'not enough memory for ',NCopy,' copies of case H'
    else
      call Sgm_HCore_Alloc(.false.,Par=.true.)
      if (.not. HInCore) Why = 'not enough memory for the in-core case-H scratch'
    end if
  end if
  if (Why /= '') then
    ! Last-resort guard: the first pass decided for both passes, so this is reached only if the conditions
    ! changed in between (e.g. a later CASPT2 call for another root with less memory)
    if (iStpGrd == 2) call SysAbendMsg('Schur_DirectH_Begin','Case H of the first pass was not saved (HDIRect), and '// &
                                       'the second pass cannot keep it in memory: '//trim(Why)//'.', &
                                       ' Rerun the gradient calculation without HDIRect.')
    if (iPrGlb >= TERSE) write(u6,'(1x,a,a)') 'HDIRect ignored, case H is stored on disk: ',trim(Why)
    return
  end if

  lgBH(:,:) = 0
  lgXH(:,:) = 0
  do iCase=iCaseH1,iCaseH2
    do iSym=1,nSym
      if (Sgm_HCore_Block(iSym,iCase) == 0) cycle
      call RHS_ALLO(nASup(iSym,iCase),nISup(iSym,iCase),lgBH(iSym,iCase))
      if (Keep) call RHS_ALLO(nASup(iSym,iCase),nISup(iSym,iCase),lgXH(iSym,iCase))
    end do
  end do
  call Sgm_HCore_Zero()
  call SetRange(1,iCaseRL)
  DirectH = .true.
  DirectH_Grad = do_grad
  DirectH_Keep = Keep
  HOnDisk = .false.
  nHTotal0 = nHTotal
  if (iPrGlb >= USUAL) write(u6,'(1x,a,i0,a,f10.3,a)') 'HDIRect: case H is kept in memory only, ',NCopy,' x', &
                                                       real(NH,kind=wp)*GB_per_Real,' GB'

end subroutine Schur_DirectH_Begin

subroutine Schur_DirectH_End()
# ifdef _MOLCAS_MPP_
  use Para_Info, only: Is_Real_Par
# endif

  ! End of direct case H for a state (EQCTL2; with DirectH_Keep CASPT2, after PRPCTL): with DirectH free the
  ! in-core copies of case H and give the vector utilities all cases again; for an energy, first keep b_H.x_H
  ! per block for the multi-state couplings (Schur_H_Coup_Dot). Otherwise only check that the utilities
  ! handle all cases (a range left restricted would silently drop case H in later steps).

  real(kind=wp) :: HCount(1)
  character(len=80) :: Line

  if (DirectH) then
    ! For the tests: the direct path was taken, and case H was neither read nor written on disk (summed over the
    ! processes, so that any process touching case H on disk shows)
    HCount(1) = real(nHTotal-nHTotal0,kind=wp)
#   ifdef _MOLCAS_MPP_
    if (Is_Real_Par()) call GADGOP(HCount,1,'+')
#   endif
    call Add_Info('CASPT2_HDIRECT',[One,HCount(1)],2,1)
    ! x_H is in the in-core scratch (Schur_Finish)
    if (.not. DirectH_Grad) call Keep_HDotBX()
    call Free_H(lgBH)
    call Free_H(lgXH)
    call Sgm_HCore_Free()
    call SetRange(1,MxCase)
    HSrc(:) = HSrc_None
    DirectH = .false.
    DirectH_Grad = .false.
    DirectH_Keep = .false.
  else if ((iVecCaseLo /= 1) .or. (iVecCaseHi /= MxCase)) then
    write(Line,'(a,i0,a,i0)') 'vector utilities still restricted to cases ',iVecCaseLo,'-',iVecCaseHi
    call SysAbendMsg('Schur_DirectH_End',trim(Line),' ')
  end if

end subroutine Schur_DirectH_End

subroutine Schur_H_Dots(What,V)
  ! With DirectH, after Schur_Finish: add the case-H dot products, from memory, to an array of block overlaps
  ! as returned by POVLVEC (blocks, sums over symmetry, over cases and the total).
  ! What  in     HDot_BX: b_H.x_H (RHS.X, energy); HDot_XX: x_H.x_H (norm); HDot_XDX: x_H.D_H x_H, D_H the
  !              diagonal of H0-E0 with the current shifts (as PSGMDIA)
  ! V     inout  array of block overlaps, V(iSym,iCase)

  integer(kind=iwp), intent(in) :: What
  real(kind=wp), intent(inout) :: V(0:8,0:MxCase)
  integer(kind=iwp) :: iCase, iSym, lg_T, lg_X, nAS, nIS
  real(kind=wp) :: Dot
  real(kind=wp), external :: RHS_DDot

  do iCase=iCaseH1,iCaseH2
    do iSym=1,nSym
      lg_X = Sgm_HCore_Block(iSym,iCase)
      if (lg_X == 0) cycle
      nAS = nASup(iSym,iCase)
      nIS = nISup(iSym,iCase)
      select case (What)
        case (HDot_BX)
          Dot = RHS_DDot(nAS,nIS,lgBH(iSym,iCase),lg_X)
        case (HDot_XX)
          Dot = RHS_DDot(nAS,nIS,lg_X,lg_X)
        case default
          call RHS_ALLO(nAS,nIS,lg_T)
          call Copy_Block(iSym,iCase,lg_X,lg_T)
          call H_Diag(iSym,iCase,lg_T,.true.)
          Dot = RHS_DDot(nAS,nIS,lg_X,lg_T)
          call RHS_FREE(lg_T)
      end select
      V(iSym,iCase) = V(iSym,iCase)+Dot
      V(0,iCase) = V(0,iCase)+Dot
      V(iSym,0) = V(iSym,0)+Dot
      V(0,0) = V(0,0)+Dot
    end do
  end do

end subroutine Schur_H_Dots

function Schur_H_Coup_Dot(iSym,iCase)
  ! With DirectH, after Schur_DirectH_End of an energy: b_H.x_H of block (iSym,iCase), the case-H part of the
  ! multi-state coupling (HCOUP: the contravariant RHS is b_H and the contravariant solution x_H in case H)
  ! iSym, iCase  in  block (iCase = iCaseH1 or iCaseH2)

  real(kind=wp) :: Schur_H_Coup_Dot
  integer(kind=iwp), intent(in) :: iSym, iCase

  if (.not. HDotBX_Set) call SysAbendMsg('Schur_H_Coup_Dot','case H is not on disk and not kept for the couplings',' ')
  Schur_H_Coup_Dot = HDotBX(iSym,iCase)

end function Schur_H_Coup_Dot

subroutine Keep_HDotBX()
  ! Keep b_H.x_H per block (HDotBX) for Schur_H_Coup_Dot, with b_H in lgBH and x_H in the in-core scratch; the
  ! order of the products is that of HCOUP_BLK and DerHEffX_BLK.

  integer(kind=iwp) :: iCase, iSym, lg_X
  real(kind=wp), external :: RHS_DDot

  HDotBX(:,:) = Zero
  do iCase=iCaseH1,iCaseH2
    do iSym=1,nSym
      lg_X = Sgm_HCore_Block(iSym,iCase)
      if (lg_X /= 0) HDotBX(iSym,iCase) = RHS_DDot(nASup(iSym,iCase),nISup(iSym,iCase),lg_X,lgBH(iSym,iCase))
    end do
  end do
  HDotBX_Set = .true.

end subroutine Keep_HDotBX

subroutine Schur_XH_Regen()
  ! With DirectH_Grad in the second pass of a multi-state gradient (EQCTL2, after the RHS; there is no
  ! amplitude equation): the first pass did not save x_H, so regenerate it from x_R (iVecX, read back from
  ! LUGRAD) as the back substitution of Schur_Finish does, x_H = -D_H^-1 (b_H + H_HR x_R), with b_H from RHSALL2
  ! in the in-core scratch. Keeps b_H in lgBH, b_H.x_H for DerHeffX and x_H in lgXH, and registers x_H as case H
  ! of iVecX, iVecC and iVecC2. With MAXIter 0, x_H = -D_H^-1 b_H as in Schur_Diag.

  use caspt2_global, only: LISTS
  use caspt2_module, only: MaxIt
  use EQSOLV, only: NLSTOT

  if (.not. DirectH_Grad) call SysAbendMsg('Schur_XH_Regen','only with direct case H for gradients',' ')
  call Copy_H(lgBH,.true.)
  ! With MAXIter 0 (diagonal CASPT2, H0 is its diagonal) the first pass formed x_H = -D_H^-1 b_H
  if (MaxIt > 0) then
    ! Lists of coupling coefficients for the coupling pass (as PCG, which the second pass does not call)
    call mma_allocate(LISTS,NLSTOT,Label='LISTS')
    call MKLIST(LISTS,NLSTOT)
    call Schur_HR(iVecX,iVecHCore,.false.)
    call mma_deallocate(LISTS)
  end if
  call Sgm_HCore_Resdia(-One)
  call Keep_HDotBX()
  call Copy_H(lgXH,.true.)
  call Schur_H_Src(iVecX,HSrc_X)
  call Schur_H_Src(iVecC,HSrc_X)
  call Schur_H_Src(iVecC2,HSrc_X)
  call IO_Stamp('Schur regeneration of x_H')

end subroutine Schur_XH_Regen

subroutine Schur_H_Scale(Fact)
  ! With DirectH_Grad, before the lambda equation (CASPT2_Res, multi-state): scale the case-H part of its
  ! right-hand side, in the in-core scratch, as PSCAVEC(Fact,iVecL,iVecL) does for the rest.
  ! Fact  in  factor

  real(kind=wp), intent(in) :: Fact
  integer(kind=iwp) :: iCase, iSym, lg

  if (.not. DirectH_Grad) return
  do iCase=iCaseH1,iCaseH2
    do iSym=1,nSym
      lg = Sgm_HCore_Block(iSym,iCase)
      if (lg /= 0) call RHS_SCAL(nASup(iSym,iCase),nISup(iSym,iCase),lg,Fact)
    end do
  end do

end subroutine Schur_H_Scale

subroutine Schur_H_MS_Lambda(Alpha,Beta)
  ! With DirectH_Grad, after the lambda equation (DENS, multi-state): the case-H part of
  ! PLCVEC(Alpha,Beta,iVecX,iVecR), in memory: scratch := Beta lambda_H + Alpha x_H, in the order of PLCVEC
  ! (RHS_SCAL, then RHS_DAXPY). The scratch then stands for case H of iVecR and of iVecC2 (made from iVecR).
  ! Alpha, Beta  in  factors of x_H and lambda_H

  real(kind=wp), intent(in) :: Alpha, Beta
  integer(kind=iwp) :: iCase, iSym, lg, nAS, nIS

  if (.not. DirectH_Grad) return
  if ((Beta == One) .and. (Alpha == Zero)) return
  do iCase=iCaseH1,iCaseH2
    do iSym=1,nSym
      lg = Sgm_HCore_Block(iSym,iCase)
      if (lg == 0) cycle
      nAS = nASup(iSym,iCase)
      nIS = nISup(iSym,iCase)
      if (Beta == Zero) then
        call Copy_Block(iSym,iCase,lgXH(iSym,iCase),lg)
        call RHS_SCAL(nAS,nIS,lg,Alpha)
      else
        call RHS_SCAL(nAS,nIS,lg,Beta)
        if (Alpha /= Zero) call RHS_DAXPY(nAS,nIS,Alpha,lgXH(iSym,iCase),lg)
      end if
    end do
  end do
  call Schur_H_Src(iVecR,HSrc_Lambda)
  call Schur_H_Src(iVecC2,HSrc_Lambda)

end subroutine Schur_H_MS_Lambda

subroutine Schur_H_Copy(iSym,iCase,Which,lg)
  ! With DirectH, after Schur_Finish: copy the case-H block (iSym,iCase) of b_H (the RHS) or of x_H from memory
  ! into the RHS array lg (nASup x nISup, allocated by the caller), in place of RHS_READ from iRHS or iVecX.
  ! iSym, iCase  in  block (iCase = iCaseH1 or iCaseH2)
  ! Which        in  HVec_B: b_H; HVec_X: x_H
  ! lg           in  handle of the target array

  integer(kind=iwp), intent(in) :: iSym, iCase, Which, lg
  integer(kind=iwp) :: lg_S

  if (Which == HVec_B) then
    lg_S = lgBH(iSym,iCase)
  else if (DirectH_Grad) then
    lg_S = lgXH(iSym,iCase)
  else
    lg_S = Sgm_HCore_Block(iSym,iCase)
  end if
  if (lg_S /= 0) then
    call Copy_Block(iSym,iCase,lg_S,lg)
  else
    call RHS_SCAL(nASup(iSym,iCase),nISup(iSym,iCase),lg,Zero)
  end if

end subroutine Schur_H_Copy

subroutine Schur_Lambda_RHS(IVECX_,IRHS_,IVECL)
  ! With DirectH_Grad, after the amplitude equation: the right-hand side of the lambda equation (CASPT2_Res),
  ! IVECL := 2 RHS + 2 (H0-E0) X with H0 without shifts, without case H on disk:
  !   R part: SIGMA_CASPT2(Two,Two,IVECX_,IVECL) after IVECL := RHS, i.e. Sgm_Sigma, with the case-H sources x_H
  !           from memory and no R -> H contributions;
  !   H part: 2 b_H + 2 (D0_H x_H + H_HR x_R) = 2 (D0_H - D_H) x_H, by the identity b_H + H_HR x_R = -D_H x_H of the
  !           back substitution (D_H with, D0_H without the shifts), into the in-core scratch, where Schur_Setup
  !           takes it as the right-hand side of the lambda equation. With MAXIter 0 (diagonal CASPT2: H0 is
  !           its diagonal, and x_H = -D_H^-1 b_H) the identity holds as well, H_HR being absent.
  ! IVECX_  in  vector with the amplitudes x_R (iVecX of the amplitude equation); unchanged on exit
  ! IRHS_   in  vector with b_R (iRHS of the amplitude equation)
  ! IVECL   in  vector receiving the right-hand side (R part)

  use caspt2_global, only: imag_shift, real_shift, sigma_p_epsilon

  integer(kind=iwp), intent(in) :: IVECX_, IRHS_, IVECL
  integer(kind=iwp) :: iCase, iSym, lg_D, lg_T, nAS, nIS
  real(kind=wp) :: SavImag, SavReal, SavSigP

  ! In-core scratch := x_H, the case-H sources
  call Copy_H(lgXH,.false.)
  SavReal = real_shift
  SavImag = imag_shift
  SavSigP = sigma_p_epsilon
  real_shift = Zero
  imag_shift = Zero
  sigma_p_epsilon = Zero
  call SetRange(1,iCaseRL)
  call PSCAVEC(One,IRHS_,IVECL)
  call Sgm_Sigma(Two,Two,IVECX_,IVECL,IVECH=iVecHCore)
  real_shift = SavReal
  imag_shift = SavImag
  sigma_p_epsilon = SavSigP
  ! Scratch := 2 (D0_H - D_H) x_H, block by block
  do iCase=iCaseH1,iCaseH2
    do iSym=1,nSym
      lg_T = Sgm_HCore_Block(iSym,iCase)
      if (lg_T == 0) cycle
      nAS = nASup(iSym,iCase)
      nIS = nISup(iSym,iCase)
      call RHS_ALLO(nAS,nIS,lg_D)
      call Copy_Block(iSym,iCase,lg_T,lg_D)
      call H_Diag(iSym,iCase,lg_T,.false.)
      call H_Diag(iSym,iCase,lg_D,.true.)
      call RHS_DAXPY(nAS,nIS,-One,lg_D,lg_T)
      call RHS_SCAL(nAS,nIS,lg_T,Two)
      call RHS_FREE(lg_D)
    end do
  end do

end subroutine Schur_Lambda_RHS

subroutine H_Diag(iSym,iCase,lg,Shifted)
  ! Multiply the case-H block (iSym,iCase) in memory by the diagonal of H0-E0, as PSGMDIA.
  ! iSym, iCase  in  block
  ! lg           in  handle (RHS_ALLO) of the block
  ! Shifted      in  with the current real, imaginary and sigma-p shifts (D_H); otherwise without (D0_H)

  use caspt2_global, only: imag_shift, real_shift, sigma_p_epsilon

  integer(kind=iwp), intent(in) :: iSym, iCase, lg
  logical(kind=iwp), intent(in) :: Shifted
  integer(kind=iwp) :: JD, nAS, nIS
  real(kind=wp) :: SavImag, SavReal, SavSigP
  real(kind=wp), allocatable :: BD(:), ID(:)

  nAS = nASup(iSym,iCase)
  nIS = nISup(iSym,iCase)
  call mma_allocate(BD,nAS,Label='BD')
  call mma_allocate(ID,nIS,Label='ID')
  JD = IDBMAT(iSym,iCase)
  call DDAFILE(LUSBT,2,BD,nAS,JD)
  call DDAFILE(LUSBT,2,ID,nIS,JD)
  if (Shifted) then
    call RHS_SGMDIA(nAS,nIS,lg,BD,ID)
  else
    SavReal = real_shift
    SavImag = imag_shift
    SavSigP = sigma_p_epsilon
    real_shift = Zero
    imag_shift = Zero
    sigma_p_epsilon = Zero
    call RHS_SGMDIA(nAS,nIS,lg,BD,ID)
    real_shift = SavReal
    imag_shift = SavImag
    sigma_p_epsilon = SavSigP
  end if
  call mma_deallocate(BD)
  call mma_deallocate(ID)

end subroutine H_Diag

subroutine Schur_H_Read(nAS,nIS,lg,iCase,iSym,iVec)
  ! In place of reading a case-H block from disk with direct case H (RHS_READ): copy block (iSym,iCase) of
  ! vector iVec from memory into the RHS array lg; abort if the vector has no case H in memory.
  ! nAS, nIS     in  dimensions of the block (as passed to RHS_READ)
  ! lg           in  handle of the target array
  ! iCase, iSym  in  block
  ! iVec         in  vector number on LURHS

  integer(kind=iwp), intent(in) :: nAS, nIS, lg, iCase, iSym, iVec
  integer(kind=iwp) :: lg_S
  character(len=80) :: Line

  if ((nAS /= nASup(iSym,iCase)) .or. (nIS /= nISup(iSym,iCase))) then
    write(Line,'(a,i0,a,i0,a,i0)') 'case-H block of vector ',iVec,', case ',iCase,', symmetry ',iSym
    call SysAbendMsg('Schur_H_Read','wrong dimensions:',trim(Line))
  end if
  lg_S = Schur_H_Handle(iSym,iCase,iVec)
  if (lg_S /= 0) then
    call Copy_Block(iSym,iCase,lg_S,lg)
  else
    call RHS_SCAL(nAS,nIS,lg,Zero)
  end if

end subroutine Schur_H_Read

function Schur_H_Handle(iSym,iCase,iVec) result(lg)
  ! With direct case H: the handle (RHS_ALLO; a global array in parallel runs) of the in-memory case-H block
  ! (iSym,iCase) of vector iVec, as registered by Schur_H_Src; 0 if case H of the vector is zero (HSrc_Zero) or the
  ! block is empty. Abort if the vector has no case H in memory, or if a non-empty block of it has no in-memory array
  ! (a zero handle there would silently be read as zeros). Not collective: with RHS_GET (one-sided) also usable on one
  ! process (MKWWOPH).
  ! iSym, iCase  in  block (iCase = iCaseH1 or iCaseH2)
  ! iVec         in  vector number on LURHS

  integer(kind=iwp) :: lg
  integer(kind=iwp), intent(in) :: iSym, iCase, iVec
  integer(kind=iwp) :: iSrc
  character(len=80) :: Line

  iSrc = HSrc_None
  if ((iVec >= 1) .and. (iVec <= MxVec)) iSrc = HSrc(iVec)
  select case (iSrc)
    case (HSrc_X)
      lg = lgXH(iSym,iCase)
    case (HSrc_Zero)
      lg = 0
    case (HSrc_Lambda)
      lg = Sgm_HCore_Block(iSym,iCase)
    case default
      write(Line,'(a,i0,a,i0,a,i0)') 'case-H block of vector ',iVec,', case ',iCase,', symmetry ',iSym
      call SysAbendMsg('Schur_H_Handle','not in memory with HDIRect:',trim(Line))
      lg = 0
  end select
  if ((lg == 0) .and. (iSrc /= HSrc_Zero) .and. (nASup(iSym,iCase)*nISup(iSym,iCase) > 0)) then
    write(Line,'(a,i0,a,i0,a,i0)') 'case-H block of vector ',iVec,', case ',iCase,', symmetry ',iSym
    call SysAbendMsg('Schur_H_Handle','no in-memory array for the non-empty',trim(Line))
  end if

end function Schur_H_Handle

subroutine Schur_H_WW_Prepare(iVec,jVec)
  ! With direct case H in parallel runs (TRDTMP, before the master process alone runs TRDACT/MKWWOP): form the
  ! case-H term of MKWWOPH, the dot product of the blocks of iVec and jVec summed over the sections of MODVEC
  ! columns as MKWWOPH does, on all processes (one-sided gets, then a synchronization), for Schur_H_WW_Dot.
  ! iVec, jVec  in  vector numbers on LURHS

  use EQSOLV, only: MODVEC

  integer(kind=iwp), intent(in) :: iVec, jVec
  integer(kind=iwp) :: iCase, IIEND, IISTA, iSym, lg_V1, lg_V2, MDVEC, nAS, nIS, NOFF, NSCT
  real(kind=wp), allocatable :: W1(:), W2(:)
  real(kind=wp), external :: DDot_

  HDotWW(:,:) = Zero
  do iCase=iCaseH1,iCaseH2
    do iSym=1,nSym
      nAS = nASup(iSym,iCase)
      nIS = nISup(iSym,iCase)
      if (NINDEP(iSym,iCase)*nAS*nIS == 0) cycle
      MDVEC = MODVEC(iSym,iCase)
      call mma_allocate(W1,nAS*nIS,Label='W1')
      call mma_allocate(W2,nAS*nIS,Label='W2')
      W1(:) = Zero
      W2(:) = Zero
      lg_V1 = Schur_H_Handle(iSym,iCase,iVec)
      lg_V2 = Schur_H_Handle(iSym,iCase,jVec)
      if (lg_V1 /= 0) call RHS_GET(nAS,nIS,lg_V1,W1)
      if (lg_V2 /= 0) call RHS_GET(nAS,nIS,lg_V2,W2)
      call GASync()
      do IISTA=1,nIS,MDVEC
        IIEND = min(IISTA-1+MDVEC,nIS)
        NSCT = nAS*(1+IIEND-IISTA)
        NOFF = nAS*(IISTA-1)
        HDotWW(iSym,iCase) = HDotWW(iSym,iCase)+DDot_(NSCT,W1(NOFF+1:),1,W2(NOFF+1:),1)
      end do
      call mma_deallocate(W1)
      call mma_deallocate(W2)
    end do
  end do
  HDotWW_Set = .true.

end subroutine Schur_H_WW_Prepare

function Schur_H_WW_Dot(iSym,iCase)
  ! The case-H term of MKWWOPH for block (iSym,iCase), formed by Schur_H_WW_Prepare (parallel runs).
  ! iSym, iCase  in  block (iCase = iCaseH1 or iCaseH2)

  real(kind=wp) :: Schur_H_WW_Dot
  integer(kind=iwp), intent(in) :: iSym, iCase

  if (.not. HDotWW_Set) call SysAbendMsg('Schur_H_WW_Dot','case-H term of the exact density not prepared',' ')
  Schur_H_WW_Dot = HDotWW(iSym,iCase)

end function Schur_H_WW_Dot

subroutine Schur_H_Add_Lambda(Scal)
  ! With DirectH_Grad, after the lambda equation (DENS): x_H := x_H + Scal lambda_H in memory, the case-H part of
  ! PLCVEC(Scal,One,iVecR,iVecX) (the vector utilities skip case H).
  ! Scal  in  factor of lambda

  real(kind=wp), intent(in) :: Scal
  integer(kind=iwp) :: iCase, iSym

  if (.not. DirectH_Grad) return
  do iCase=iCaseH1,iCaseH2
    do iSym=1,nSym
      if (lgXH(iSym,iCase) == 0) cycle
      call RHS_DAXPY(nASup(iSym,iCase),nISup(iSym,iCase),Scal,Sgm_HCore_Block(iSym,iCase),lgXH(iSym,iCase))
    end do
  end do

end subroutine Schur_H_Add_Lambda

subroutine Schur_H_Src(iVec,iSrc)
  ! Register the case-H source in memory of vector iVec for Schur_H_Read.
  ! iVec  in  vector number on LURHS
  ! iSrc  in  HSrc_None, HSrc_X, HSrc_Lambda or HSrc_Zero

  integer(kind=iwp), intent(in) :: iVec, iSrc

  if ((iVec < 1) .or. (iVec > MxVec)) call SysAbendMsg('Schur_H_Src','vector number out of range',' ')
  if (.not. DirectH) return
  HSrc(iVec) = iSrc

end subroutine Schur_H_Src

subroutine Free_H(lgC)
  ! Free an in-core copy of case H (lgBH or lgXH) and zero its handles.
  ! lgC  inout  handles of the copy (0 for empty blocks)

  integer(kind=iwp), intent(inout) :: lgC(8,iCaseH1:iCaseH2)
  integer(kind=iwp) :: iCase, iSym

  do iCase=iCaseH1,iCaseH2
    do iSym=1,nSym
      if (lgC(iSym,iCase) /= 0) call RHS_FREE(lgC(iSym,iCase))
      lgC(iSym,iCase) = 0
    end do
  end do

end subroutine Free_H

subroutine Copy_H(lgC,ToC)
  ! Copy between the in-core case-H scratch and an in-core copy of case H (lgBH: b_H, lgXH: x_H).
  ! lgC  in  handles of the copy (0 for empty blocks)
  ! ToC  in  .true.: copy := scratch; .false.: scratch := copy

  integer(kind=iwp), intent(in) :: lgC(8,iCaseH1:iCaseH2)
  logical(kind=iwp), intent(in) :: ToC
  integer(kind=iwp) :: iCase, iSym

  do iCase=iCaseH1,iCaseH2
    do iSym=1,nSym
      if (lgC(iSym,iCase) == 0) cycle
      if (ToC) then
        call Copy_Block(iSym,iCase,Sgm_HCore_Block(iSym,iCase),lgC(iSym,iCase))
      else
        call Copy_Block(iSym,iCase,lgC(iSym,iCase),Sgm_HCore_Block(iSym,iCase))
      end if
    end do
  end do

end subroutine Copy_H

subroutine Copy_Block(iSym,iCase,lg_S,lg_T)
  ! Copy the case-H block (iSym,iCase) (nASup x nISup) from the RHS array lg_S to the RHS array lg_T.
  ! iSym, iCase  in  block
  ! lg_S, lg_T   in  handles (RHS_ALLO) of the source and the target

  integer(kind=iwp), intent(in) :: iSym, iCase, lg_S, lg_T

  call RHS_SCAL(nASup(iSym,iCase),nISup(iSym,iCase),lg_T,Zero)
  call RHS_DAXPY(nASup(iSym,iCase),nISup(iSym,iCase),One,lg_S,lg_T)

end subroutine Copy_Block

subroutine Schur_RHS(IVEC,IVECH)
  ! IVEC_R := IVEC_R - H_RH Y_H (reduced right-hand side), Y_H from the H part of IVECH, which is not changed.
  ! IVEC   in  vector (SR basis)
  ! IVECH  in  vector holding Y_H: IVEC, or iVecHCore for the in-core scratch

  integer(kind=iwp), intent(in) :: IVEC, IVECH
  real(kind=wp) :: CPU, CPU0, CPU1, TIO, TIO0, TIO1

  call Sgm_Init()
  call SetRange(1,iCaseRL)
  call PTRTOC(1,IVEC,IVEC)
  call Sgm_Fock_Setup()
  call TIMING(CPU0,CPU,TIO0,TIO)
  call Sgm_Lower(-One,IVEC,IVEC,iCaseH1,iCaseH2,IVECH)
  call TIMING(CPU1,CPU,TIO1,TIO)
  call Sgm_Fock_Free()
  call PTRTOSR(0,IVEC,IVEC)
  CPUSGM = CPUSGM+(CPU1-CPU0)
  TIOSGM = TIOSGM+(TIO1-TIO0)

end subroutine Schur_RHS

subroutine Schur_Print_Sizes()
  ! Print the number of amplitudes, the size of case H and the largest remaining case.

  integer(kind=iwp) :: iCase, iCaseBig, nBig

  if (iPrGlb < USUAL) return
  nBig = 0
  iCaseBig = 1
  do iCase=1,iCaseRL
    if (Case_Size(iCase,iCase) > nBig) then
      nBig = Case_Size(iCase,iCase)
      iCaseBig = iCase
    end if
  end do
  write(u6,*)
  write(u6,'(1x,a)') 'Schur-complement solver: case H (BJAI) eliminated exactly, PCG on cases 1-11'
  write(u6,'(1x,a,i14)') '  Total number of amplitudes (SR basis):  ',Case_Size(1,nCases)
  write(u6,'(1x,a,i14,a,f6.2,a)') '  Case H (12,13), never iterated:         ',Case_Size(iCaseH1,iCaseH2),'  (', &
                                  Percent*real(Case_Size(iCaseH1,iCaseH2),kind=wp)/real(max(1,Case_Size(1,nCases)),kind=wp), &
                                  ' %)'
  write(u6,'(1x,a,i14,a,i3,a)') '  Largest remaining case:                 ',nBig,'  (case',iCaseBig,')'

end subroutine Schur_Print_Sizes

function Case_Size(iCaseLo,iCaseHi)
  ! Number of amplitudes (SR basis, all symmetries) in cases iCaseLo..iCaseHi.

  integer(kind=iwp) :: Case_Size
  integer(kind=iwp), intent(in) :: iCaseLo, iCaseHi
  integer(kind=iwp) :: iCase

  Case_Size = 0
  do iCase=iCaseLo,iCaseHi
    Case_Size = Case_Size+sum(nInDep(1:nSym,iCase)*nISup(1:nSym,iCase))
  end do

end function Case_Size

subroutine SetRange(iLo,iHi)
  ! Restrict the vector utilities to cases iLo..iHi.

  integer(kind=iwp), intent(in) :: iLo, iHi

  iVecCaseLo = iLo
  iVecCaseHi = iHi

end subroutine SetRange

end module Schur_Solver
