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
! the lambda equation of the analytic gradients (PCG_RES); the PCG iterations are in CASPT2_PCG.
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
! Direct case H (keyword HDIRect, energy-only runs; DirectH, decided by Schur_DirectH_Begin before the RHS is
! formed): case H is never stored on disk. Its right-hand side b_H goes from RHSALL2 into the in-core scratch
! and is kept in a second in-core copy (lgBH); after the iterations the scratch holds x_H. The vector
! utilities stay restricted to cases 1-11 until Schur_DirectH_End, and the case-H parts of the energy, the
! norm and the variational energy are formed in memory (Schur_H_Dots), with the identity
! H_HR x_R = -(b_H + D_H x_H) (D_H with the shifts) for the coupling term of the variational energy.
! Case H on disk is then never written (EQSOLV HOnDisk = .false.), and RHS_READ aborts on any read of it.
! Schur_DirectH_End reports CASPT2_HDIRECT (Add_Info) = 1 and the number of case-H blocks read or written on
! disk in between, which must be 0.

use EQSOLV, only: HOnDisk, iCaseH1, iCaseH2, iCaseRL, IDBMAT, iRHS, iVecCaseHi, iVecCaseLo, iVecR, iVecX
use INPUTDATA, only: Input
use caspt2_global, only: iPrGlb, LUSBT
use caspt2_module, only: CPUSGM, MxCase, nASup, nCases, nInDep, nISup, nSym, TIOSGM
use Sigma_Passes, only: HInCore, iVecHCore, Sgm_Fock_Free, Sgm_Fock_Setup, Sgm_HCore_Alloc, Sgm_HCore_Block, Sgm_HCore_Free, &
                        Sgm_HCore_Resdia, Sgm_HCore_Zero, Sgm_Init, Sgm_Lower, Sgm_Upper
use Vec_Backup, only: BackupVecs
use IO_Stamp_Mod, only: IO_Stamp, nHTotal
use PrintLevel, only: DEBUG, TERSE, USUAL
use stdalloc, only: mma_allocate, mma_deallocate, mma_maxDBLE
use Constants, only: Zero, One
use Definitions, only: wp, iwp, u6

implicit none
private

! Size of one real number in GB, and the factor for a percentage
real(kind=wp), parameter :: GB_per_Real = 8.0e-9_wp, Percent = 100.0_wp
! Selectors of Schur_H_Dots and Schur_H_Copy
integer(kind=iwp), parameter, public :: HDot_BX = 1, HDot_XX = 2, HDot_XDX = 3, HVec_B = 1, HVec_X = 2
! HDIRect needs DirectH_MemFactor x |H| reals: two copies of case H, leaving at least half of the memory for the
! rest (RHS construction, sigma)
integer(kind=iwp), parameter :: DirectH_MemFactor = 4

! Direct case H is active (set by Schur_DirectH_Begin, reset by Schur_DirectH_End)
logical(kind=iwp), protected :: DirectH = .false.
! Handles (RHS_ALLO) of the in-core copy of b_H with DirectH; 0 for empty blocks
integer(kind=iwp) :: lgBH(8,iCaseH1:iCaseH2) = 0
! Case-H blocks read or written on disk (IO_Stamp_Mod nHTotal) at Schur_DirectH_Begin
integer(kind=iwp) :: nHTotal0 = 0

public :: DirectH, Schur_DirectH_Begin, Schur_DirectH_End, Schur_Finish, Schur_H_Copy, Schur_H_Dots, Schur_Setup, Schur_Sigma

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
    call Copy_H(.true.)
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

subroutine Schur_Finish(IVECT)
  ! End of the Schur solver: free the in-core scratch; back substitution X_H = Y_H - D_H^-1 H_HR X_R; set the
  ! H part of the residual to its exact value, zero; restore the vector utilities to all cases. At print
  ! level DEBUG, also compute the residual norm of the full, unreduced system as a check.
  ! With DirectH: x_H = -D_H^-1 (b_H + H_HR x_R) in the in-core scratch, from the copy of b_H; nothing of case H
  ! on disk, the scratch is kept (Schur_DirectH_End frees it) and the utilities stay restricted to cases 1-11.
  ! IVECT  in  scratch vector of the solver

  integer(kind=iwp), intent(in) :: IVECT
  real(kind=wp) :: OVLAPS(0:8,0:MxCase)

  if (DirectH) then
    call IO_Stamp('Schur iterations')
    call Copy_H(.false.)
    call Schur_HR(iVecX,iVecHCore,.false.)
    call Sgm_HCore_Resdia(-One)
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
  ! EQCTL2 before the right-hand side is formed. Direct case H needs SCHUr, RI/Cholesky integrals with the
  ! RHSALL2 algorithm, a serial run, an energy-only (single-state) calculation and memory for two copies of
  ! case H; otherwise the standard storage is used and a message says why. With DirectH the in-core case-H
  ! scratch (zeroed, for b_H) and the copy lgBH are allocated, and the vector utilities are restricted to
  ! cases 1-11.

# ifdef _MOLCAS_MPP_
  use Para_Info, only: Is_Real_Par
# endif
  use caspt2_global, only: do_grad
  use caspt2_module, only: HZERO, IfChol, IFDENS, IFMSCOUP, IFPROP, MaxIt, RHSDIRECT
  use ChoCASPT2, only: iALGO
  use SC_NEVPT2, only: do_FIC

  integer(kind=iwp) :: iCase, iSym, MaxMem, NH
  character(len=80) :: Why

  DirectH = .false.
  HOnDisk = .true.
  if (.not. Input%SchurDirectH) return
  Why = ' '
  if (.not. Input%Schur) then
    Why = 'needs SCHUr'
  else if (Input%SchurDisk) then
    Why = 'not with SCHDisk'
  else if (.not.(IfChol .and. (iALGO == 1))) then
    Why = 'needs RI or Cholesky integrals'
  else if (RHSDIRECT) then
    Why = 'not with RHSD'
  else if (do_grad .or. IFDENS .or. IFPROP .or. IFMSCOUP) then
    Why = 'energy only: not with gradients, densities, properties or multi-state couplings'
  else if ((HZERO == 'DYALL') .or. (.not. do_FIC)) then
    Why = 'not with PC-NEVPT2'
  else if (MaxIt == 0) then
    Why = 'not with MAXIter 0'
  end if
# ifdef _MOLCAS_MPP_
  if ((Why == ' ') .and. Is_Real_Par()) Why = 'serial runs only'
# endif
  if (Why == ' ') then
    NH = Case_Size(iCaseH1,iCaseH2)
    call mma_maxDBLE(MaxMem)
    if (DirectH_MemFactor*NH > MaxMem) then
      Why = 'not enough memory for two copies of case H'
    else
      call Sgm_HCore_Alloc(.false.)
      if (.not. HInCore) Why = 'not enough memory for the in-core case-H scratch'
    end if
  end if
  if (Why /= ' ') then
    if (iPrGlb >= TERSE) write(u6,'(1x,a,a)') 'HDIRect ignored, case H is stored on disk: ',trim(Why)
    return
  end if

  lgBH(:,:) = 0
  do iCase=iCaseH1,iCaseH2
    do iSym=1,nSym
      if (Sgm_HCore_Block(iSym,iCase) /= 0) call RHS_ALLO(nASup(iSym,iCase),nISup(iSym,iCase),lgBH(iSym,iCase))
    end do
  end do
  call Sgm_HCore_Zero()
  call SetRange(1,iCaseRL)
  DirectH = .true.
  HOnDisk = .false.
  nHTotal0 = nHTotal
  if (iPrGlb >= USUAL) write(u6,'(1x,a,f10.3,a)') 'HDIRect: case H is kept in memory only, 2 x', &
    real(NH,kind=wp)*GB_per_Real,' GB'

end subroutine Schur_DirectH_Begin

subroutine Schur_DirectH_End()
  ! End of the equation solution of a state (EQCTL2): with DirectH free the in-core copies of case H and give
  ! the vector utilities all cases again. Otherwise only check that they handle all cases (a range left
  ! restricted would silently drop case H in later steps).

  integer(kind=iwp) :: iCase, iSym
  character(len=80) :: Line

  if (DirectH) then
    ! For the tests: the direct path was taken, and case H was neither read nor written on disk
    call Add_Info('CASPT2_HDIRECT',[One,real(nHTotal-nHTotal0,kind=wp)],2,1)
    do iCase=iCaseH1,iCaseH2
      do iSym=1,nSym
        if (lgBH(iSym,iCase) /= 0) call RHS_FREE(lgBH(iSym,iCase))
        lgBH(iSym,iCase) = 0
      end do
    end do
    call Sgm_HCore_Free()
    call SetRange(1,MxCase)
    DirectH = .false.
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
  integer(kind=iwp) :: iCase, iSym, JD, lg_T, lg_X, nAS, nIS
  real(kind=wp) :: Dot
  real(kind=wp), allocatable :: BD(:), ID(:)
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
          call mma_allocate(BD,nAS,Label='BD')
          call mma_allocate(ID,nIS,Label='ID')
          JD = IDBMAT(iSym,iCase)
          call DDAFILE(LUSBT,2,BD,nAS,JD)
          call DDAFILE(LUSBT,2,ID,nIS,JD)
          call RHS_ALLO(nAS,nIS,lg_T)
          call Copy_Block(iSym,iCase,lg_X,lg_T)
          call RHS_SGMDIA(nAS,nIS,lg_T,BD,ID)
          Dot = RHS_DDot(nAS,nIS,lg_X,lg_T)
          call RHS_FREE(lg_T)
          call mma_deallocate(BD)
          call mma_deallocate(ID)
      end select
      V(iSym,iCase) = V(iSym,iCase)+Dot
      V(0,iCase) = V(0,iCase)+Dot
      V(iSym,0) = V(iSym,0)+Dot
      V(0,0) = V(0,0)+Dot
    end do
  end do

end subroutine Schur_H_Dots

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
  else
    lg_S = Sgm_HCore_Block(iSym,iCase)
  end if
  if (lg_S /= 0) then
    call Copy_Block(iSym,iCase,lg_S,lg)
  else
    call RHS_SCAL(nASup(iSym,iCase),nISup(iSym,iCase),lg,Zero)
  end if

end subroutine Schur_H_Copy

subroutine Copy_H(ToB)
  ! Copy between the in-core case-H scratch and the copy of b_H (lgBH).
  ! ToB  in  .true.: lgBH := scratch; .false.: scratch := lgBH

  logical(kind=iwp), intent(in) :: ToB
  integer(kind=iwp) :: iCase, iSym, lg_S, lg_T

  do iCase=iCaseH1,iCaseH2
    do iSym=1,nSym
      if (lgBH(iSym,iCase) == 0) cycle
      if (ToB) then
        lg_S = Sgm_HCore_Block(iSym,iCase)
        lg_T = lgBH(iSym,iCase)
      else
        lg_S = lgBH(iSym,iCase)
        lg_T = Sgm_HCore_Block(iSym,iCase)
      end if
      call Copy_Block(iSym,iCase,lg_S,lg_T)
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
