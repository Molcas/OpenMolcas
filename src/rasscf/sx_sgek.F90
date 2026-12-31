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
!  SX_SGEK
!
!> @brief
!>   S-GEK orbital step of the two-step optimizer (SXSOlver = SGEK): replaces
!>   the solution of the super-CI equations, the quasi-Newton update (QUNE)
!>   is kept.
!>
!> @details
!> In a macro iteration of the two-step optimizer the CI coefficients (and so
!> the densities D, P) are fixed while the orbitals are optimized. Instead of
!> the super-CI step, a short loop of micro iterations minimizes the energy
!> E(kappa) of C(kappa) = C0 exp(kappa) at fixed D, P, from exact energies and
!> gradients (Cholesky/RI: one Fock build with the inactive and the active
!> density and the (pu|vx) integrals per point, SO_Point_Ints and
!> SO_Orbitals_Point; conventional integrals: the inactive Fock matrix,
!> SO_FI_AO, and the active-pair J/K transformation, SO_Orbitals) with
!> steps from a gradient-enhanced Kriging surrogate (GEK_Optimizer, as in the
!> S-GEK of SCF) built on these points in the subspace of the step and
!> gradient differences:
!>   * point 1 = C0; its step is the Newton step with the diagonal of the
!>     orbital Hessian (exact for the rotations with an active orbital, the
!>     super-CI one otherwise; floored at HdFloor), capped at the largest
!>     element of the super-CI step;
!>   * once all energies agree to eps_E = 1e-13 max(1,|E|) (round-off), a
!>     BFGS step in the same subspace replaces the GEK step and the result is
!>     the point with the smallest gradient (energies cannot rank the points);
!>     otherwise the result is the point with the lowest energy;
!>   * pairs that are exactly redundant at fixed D (an active orbital with
!>     D_tt = 2 against inactive ones, D_tt = 0 against secondary ones) are
!>     not optimized;
!>   * with RAS/GAS spaces, the rotations between active orbitals of the same
!>     irrep in different spaces (IZROT = 0, as in the super-CI path) are
!>     optimized with the others (Add_Active_Pairs; the prior diagonal is the
!>     exact one, Orb_Precond); active pairs in the same space are redundant;
!>   * with SUPSym, pairs of orbitals with different supersymmetry labels
!>     (IXSYM) are not optimized either (forbidden as in the super-CI path:
!>     FOCK, SXHAM, ROTORB), so the points and the step stay in the allowed
!>     space; with ATOM/LINEar the labels are those SPHPUR/LINPUR derive
!>     from the orbitals after each ROTORB, so the same holds;
!>   * a singular GEK fit ends the loop (the best point so far is the result,
!>     one line in the output).
!> The result kappa* overwrites the super-CI vector X in ROTORB's layout, so
!> that QUNE and ROTORB work on it as on the super-CI step. Rotations that
!> are not optimized (redundant or forbidden) are zero.
!>
!> Not covered (SX_SGEK_Covered; super-CI steps then, one line in the output
!> and the label SXSGEK_PASS in the verification data): what the second-order
!> energy model does not cover (SO_Model_Reason: a self-consistent reaction
!> field, ESPF with Tinker, CAS-DFT, orbital-free embedding, CASVB), a CI
!> solver without deterministic RDMs (Solver_Deterministic_RDMs: NECI,
!> CC-CI), too little memory. Without active orbitals the step optimizes the
!> inactive-secondary rotations. Fixed
!> one-electron terms are covered: a potential embedding (EMBEdding of
!> SEWARD) and a static ESPF potential (both part of the one-electron
!> Hamiltonian on file), a reaction field of a previous run (RFPErt; the
!> one-electron Hamiltonian of SGFCIN, SO_Keep_Fixed). The step works at
!> fixed CI and uses only the orbitals and the state-averaged D and P that
!> SXCTL receives, as the solver returned them; it needs no CI vectors, so
!> the external solvers (QCMaquis, Block, CheMPS2, Dice) are covered.
!>
!> Parallel runs: every process evaluates every micro point (SO_Point_Ints,
!> SO_FI_AO and SO_Orbitals contain the collective operations), and every decision is taken
!> from data of process 0 (Rank0_Bcast), so that all processes take the same
!> points and call the collectives in the same order. Per macro iteration:
!>   SX_SGEK_Covered: Bcast(Covered);
!>   point 1: Cholesky/RI: SO_Point_Ints [Fock_Build + GADgop of FI, FA and
!>            (pu|vx)], SO_Orbitals [its own reductions; for the prior Hd only],
!>            SO_Orbitals_Point [none]; conventional: SO_FI_AO, SO_Orbitals [none
!>            in SO_FI_AO; SO_Orbitals' own]; then Bcast(Hd), Bcast(E_1),
!>            Bcast(g_1), Bcast(Cap);
!>   each micro step: Bcast(RFO_Failed) (both branches) and, GEK branch,
!>            Bcast(Fit_Failed) (soft failure: all leave the loop here on
!>            process 0's verdict); then Bcast(dq) (GEK or BFGS step); the point:
!>            SO_Point_Ints + SO_Orbitals_Point (Cholesky/RI) or SO_FI_AO +
!>            SO_Orbitals as above, Bcast(E_n), Bcast(g_n);
!>   end: Bcast(X) (kappa*); iBest, ELower and SX_SGEK_Defer then follow from
!>        identical data on every process.

module SX_SGEK

use SO_Dense, only: nOrbT, SO_Build_Eff, SO_Dense_Free, SO_Dense_Setup, SO_Energy, SO_Exp_Rotate, SO_FI_AO, SO_Gradient, &
                    SO_Model_Reason, SO_Orbitals, SO_Orbitals_Point, SO_Point_Avail, SO_Point_Ints
use RAS_Solver, only: Solver_Deterministic_RDMs
use SO_WMK_Step, only: Orb_Precond, Rotation_List
use Kriging_mod, only: Fit_Failed, Fit_NoAbort, H_min_l, RFO_Failed, RFO_NoAbort, ThrGrd_GEK
use rasscf_global, only: ITER, IXSYM, IZROT, NACPAR, NACPR2, THRE
use Index_Functions, only: nTri_Elem
use Orbital_Spaces, only: nAsh, nBas, nFro, nIsh, nOrb, nSsh, nSym, nTot1, nTot2
use Rank0_Sync, only: Rank0_Bcast
use output_ras, only: IPRLOC
use PrintLevel, only: DEBUG
use BLAS_wrappers, only: dgemm_, dgemv_
use stdalloc, only: mma_allocate, mma_deallocate, mma_maxDBLE
use Constants, only: Zero, One, Two, Ten, Half
use Definitions, only: wp, iwp, u6

implicit none
private

! SX_SGEK_On: keyword SXSOlver = SGEK (proc_inp; two-step optimizer only).
! nUsed, nPass, nSoft: macro iterations of this run in which the S-GEK step
! was taken, was not used (not covered), or ended its loop on a singular GEK
! fit or a failed RS-RFO step (SX_SGEK_Finish); nRFOFail: the latter alone;
! nDefer: convergence tests deferred by SX_SGEK_Defer.
! SX_SGEK_Defer: the last S-GEK step lowers the exact fixed-CI energy by
! more than THRE and more than its round-off EpsE_Rel max(1,|E|) (ELower;
! below that the lowering is noise and would defer at random), so the
! orbitals of this macro iteration are not
! stationary: RASSCF does not declare convergence (SX_SGEK_Deferred). Without
! it a run at a super-CI saddle passes the tests (DE, BLB, ROT < THRTE = 0.1)
! and then applies the escape step in the final iteration.
integer(kind=iwp) :: nDefer = 0, nPass = 0, nRFOFail = 0, nSoft = 0, nUsed = 0
real(kind=wp) :: ELower = Zero
logical(kind=iwp) :: SX_SGEK_Defer = .false., SX_SGEK_On = .false.

! MaxMicro: micro iterations (exact points after C0) per macro iteration;
! HdFloor: floor of the Hessian diagonal of the prior; GFrac: the loop stops
! when |g| <= GFrac |g(C0)|; Bias: largest GEK bias; SORange_BLB: below this
! (half the largest gradient element) GEK_Optimizer takes its second-order
! step restriction (SOFact = 1, else 1e4); H_Min_GEK: lower bound of the
! Hessian diagonal used for the GEK characteristic lengths; MaxNano: largest
! number of steps on the surrogate; EpsE_Rel: energies equal within
! EpsE_Rel max(1,|E|) are round-off
integer(kind=iwp), parameter :: MaxMicro = 10, MaxNano = 50
real(kind=wp), parameter :: Bias = Ten, EpsE_Rel = 1.0e-13_wp, GFrac = 0.1_wp, H_Min_GEK = 0.025_wp, HdFloor = 0.025_wp, &
                            SORange_BLB = 1.0e-2_wp

public :: SX_SGEK_Covered, SX_SGEK_Defer, SX_SGEK_Deferred, SX_SGEK_Finish, SX_SGEK_On, SX_SGEK_Reset, SX_SGEK_Step

contains

!> Start of a RASSCF run (proc_inp): S-GEK step off, counters zero
subroutine SX_SGEK_Reset()
  SX_SGEK_On = .false.
  SX_SGEK_Defer = .false.
  nDefer = 0
  nPass = 0
  nRFOFail = 0
  nSoft = 0
  nUsed = 0
end subroutine SX_SGEK_Reset

!> Can the S-GEK step be used in this macro iteration? If not, one line in
!> the output (first time only) and the iteration is counted for
!> SX_SGEK_Finish; the caller keeps the super-CI step.
function SX_SGEK_Covered() result(Covered)
  logical(kind=iwp) :: Covered
  integer(kind=iwp) :: MaxDbl
  character(len=40) :: Why
  ! the free memory: the smallest over the processes, so that no process is
  ! admitted to a step it cannot hold (collective: before any branch)
  call mma_maxDBLE(MaxDbl)
  call GAIGOP_SCAL(MaxDbl,'min')
  Why = SO_Model_Reason()
  if ((Why == '') .and. (.not. Solver_Deterministic_RDMs())) Why = 'CI solver without deterministic RDMs'
  if (Why == '') then
    if (SGEK_Memory_Need() > MaxDbl) Why = 'memory'
  end if
  Covered = (Why == '')
  ! the decision of process 0 holds on every process
  call Rank0_Bcast(Covered)
  if ((.not. Covered) .and. (Why == '')) Why = 'decided by process 0'
  if (Covered) return
  if (nPass == 0) write(u6,'(6X,3A)') 'S-GEK orbital step not used (',trim(Why),'): super-CI steps'
  nPass = nPass+1
end function SX_SGEK_Covered

!> The memory the S-GEK step needs at its peak, in reals (measured: 0.96-1.02
!> of the free memory at the smallest MOLCAS_MEM at which a run completes, on
!> the cases where S-GEK sets the peak). nO = sum of nFro+nOrb, nA = sum of nAsh.
!>   step:  orbitals, FI/FA, the rotation matrices of the series and the point
!>          and gradient stores (nO^2 bounds the number of rotations)
!>   C0:    the integrals of the frame origin in compact mode (JM, KM), the
!>          H/FI/FA/AM squares, CMO_Cur; with Cholesky/RI the JK2 pass of
!>          Fock_Build, whose own rule needs 2 W + R free (fock_build_lk_mod),
!>          else SO_Orbitals would fall back to the MO Cholesky store
!>   point: (pw|xy) of SO_Point_Ints, the D_A factor and its work square, then
!>          JM of SO_Orbitals_Point (the C0 integrals are freed before)
!>   FB:    one Cholesky vector batch of the LK loop of Fock_Build (it batches
!>          down to one vector and stops below that); nRS bounded by the
!>          largest reduced set
!>   conventional (no Cholesky/RI): the C0 squares and the square buffer of
!>          the MO transformation instead of point and FB
!> Peak = step + max(C0, point) + FB.
function SGEK_Memory_Need() result(Need)
  use Cho_JK2, only: JK2_Pairs_All, JK2_Size, JK2_Work
  use Cho_PWXY, only: PWXY_Size
  use Cholesky, only: nnBstR
  integer(kind=iwp) :: Need
  integer(kind=iwp) :: iU0(8), mxB, nA8(8), nAt, nBt, nC0, nFB, nJK2, nO, nO8(8), nOccMx, nPt, nRSMx, nStep, nWk
  logical(kind=iwp) :: Cho
  nA8(:) = 0
  nA8(1:nSym) = nAsh(1:nSym)
  nO8(:) = 0
  nO8(1:nSym) = nFro(1:nSym)+nOrb(1:nSym)
  iU0(:) = 0
  nO = sum(nO8(1:nSym))
  nAt = sum(nAsh(1:nSym))
  nBt = sum(nBas(1:nSym))
  mxB = maxval(nBas(1:nSym))
  nOccMx = maxval(nFro(1:nSym)+nIsh(1:nSym)+nAsh(1:nSym))
  nStep = nTot2+2*nTot1+5*nO**2+2*nO**2*(MaxMicro+1)
  call DecideOnCholesky(Cho)
  nJK2 = 0
  nWk = 0
  nFB = 0
  if (Cho) then
    nJK2 = JK2_Size(nSym,JK2_Pairs_All,nA8,iU0,nO8)
    nWk = JK2_Work(nSym,JK2_Pairs_All,nA8,iU0,nBas)
    nPt = PWXY_Size(nSym,nO8,nA8)+2*mxB**2+nO**2*nAt**2+4*nO**2+nTot2
    nRSMx = maxval(nnBstR(1:nSym,1))
    ! per reduced-set element: 5 map integers (LK_Map_nInt_per_RS), <= nA^2 J accumulators of the
    ! JK2 extra (mJKrs), 4 = Drs and Frs for two densities; per vector (nVec = 1): Lrs, the half-
    ! transformed vectors, L_Full, the extras' vectors (mAct, mJK)
    nFB = nRSMx*(5+nAt**2+4)+nRSMx+2*mxB*max(nOccMx,1)+nBt**2+4*nAt*nBt+nAt**2
  else
    nPt = maxval(nO8(1:nSym))**2+nTot2
  end if
  nC0 = 2*nO**2*nAt**2+4*nO**2+nTot2+2*nWk+nJK2
  Need = nStep+max(nC0,nPt)+nFB
end function SGEK_Memory_Need

!> End of the run (SXCTL, IFINAL = 1): for the verification tests, each only
!> if it happened: the S-GEK step was taken (SXSGEK_USED), was not used in an
!> iteration (SXSGEK_PASS), a loop ended on a singular GEK fit or a failed
!> RS-RFO step (SXSGEK_SOFT), on a failed RS-RFO step (SXSGEK_RFOFAIL)
subroutine SX_SGEK_Finish()
  if (.not. SX_SGEK_On) return
  if (nUsed > 0) call Add_Info('SXSGEK_USED',[One],1,8)
  if (nPass > 0) call Add_Info('SXSGEK_PASS',[One],1,8)
  if (nSoft > 0) call Add_Info('SXSGEK_SOFT',[One],1,8)
  if (nRFOFail > 0) call Add_Info('SXSGEK_RFOFAIL',[One],1,8)
  if (nDefer > 0) call Add_Info('SXSGEK_DEFER',[One],1,8)
end subroutine SX_SGEK_Finish

!> The convergence test of this macro iteration is deferred (rasscf.F90):
!> counted for SX_SGEK_Finish, one line in the output
subroutine SX_SGEK_Deferred()
  nDefer = nDefer+1
  write(u6,'(6X,A,I4,A,ES10.3,A)') 'S-GEK orbital step, iteration',ITER,': fixed-CI energy lowering',ELower, &
                                   ' > max(THRE, round-off), convergence deferred'
end subroutine SX_SGEK_Deferred

!> The S-GEK orbital step from C0 at fixed D (NACPAR, symmetry blocked as in
!> SXHAM) and P (NACPR2). X (nX, ROTORB's layout: per irrep
!> X(kOff + r + noc (p - nio - 1)) = kappa(p,r), p > r local orbital indices,
!> nio inactive, noc occupied orbitals of the irrep) holds the super-CI step
!> on entry (its largest element caps the first step) and kappa* on exit.
subroutine SX_SGEK_Step(C0,D,P,nX,X)
  real(kind=wp), intent(in) :: C0(nTot2), D(NACPAR), P(NACPR2)
  integer(kind=iwp), intent(in) :: nX
  real(kind=wp), intent(inout) :: X(nX)
  integer(kind=iwp) :: gOff, i, iBest, iSym, k, kOff, nAdd, nFb, nio, nNoise, no, noc, np, nPar, nPt, nr, nRem
  real(kind=wp) :: Cap, E1, EpsE, g1, gn
  logical(kind=iwp) :: Noise, Use_Pt
  integer(kind=iwp), allocatable :: KMap(:), KPos(:,:), Pp(:), Pq(:)
  real(kind=wp), allocatable :: Cx(:), Dp(:), dq(:), Ep(:), FAx(:), FIx(:), Gm(:,:), Gp(:,:), Hd(:), Km(:,:), Pcur(:), PW(:), &
                                Qp(:,:)
  logical(kind=iwp), allocatable :: IsA(:,:)

  nUsed = nUsed+1
  call mma_allocate(Dp,NACPAR,Label='SG_D')
  call mma_allocate(Pcur,NACPR2,Label='SG_P')
  Dp(:) = D(:)
  Pcur(:) = P(:)
  call SO_Dense_Setup(Dp,Pcur)
  call Rotation_List(nPar,Pp,Pq,IsA)
  call Add_Active_Pairs(nPar,Pp,Pq,IsA,nAdd)
  call Remove_Redundant(Dp,size(Pp,kind=iwp),Pp,Pq,nPar,nRem)
  call Remove_Forbidden(nPar,Pp,Pq,nFb)
  ! map the rotations (Pp > Pq, global index over frozen + orbitals per irrep) -> position in X
  call mma_allocate(KPos,nOrbT,nOrbT,Label='SG_KPos')
  KPos(:,:) = 0
  kOff = 0
  gOff = 0
  do iSym=1,nSym
    nio = nIsh(iSym)
    noc = nio+nAsh(iSym)
    no = nOrb(iSym)
    if ((noc > 0) .and. (nAsh(iSym)+nSsh(iSym) > 0)) then
      do nr=1,noc
        do np=max(nr+1,nio+1),no
          KPos(gOff+nFro(iSym)+np,gOff+nFro(iSym)+nr) = kOff+nr+noc*(np-nio-1)
        end do
      end do
    end if
    kOff = kOff+noc*(nAsh(iSym)+nSsh(iSym))
    gOff = gOff+nFro(iSym)+no
  end do
  if (kOff /= nX) call SysAbendMsg('SX_SGEK_Step','X length mismatch','')
  call mma_allocate(KMap,nPar,Label='SG_KMap')
  do i=1,nPar
    KMap(i) = KPos(Pp(i),Pq(i))
    if (KMap(i) == 0) call SysAbendMsg('SX_SGEK_Step','orbital rotation without an X position','')
  end do
  call mma_deallocate(KPos)
  Cap = maxval(abs(X))
  call mma_allocate(Km,nOrbT,nOrbT,Label='SG_K')
  call mma_allocate(Cx,nTot2,Label='SG_Cx')
  call mma_allocate(FIx,nTot1,Label='SG_FIx')
  call mma_allocate(FAx,nTot1,Label='SG_FAx')
  call mma_allocate(Gm,nOrbT,nOrbT,Label='SG_G')
  call mma_allocate(Qp,nPar,MaxMicro+1,Label='SG_Q')
  call mma_allocate(Gp,nPar,MaxMicro+1,Label='SG_Gp')
  call mma_allocate(Ep,MaxMicro+1,Label='SG_E')
  call mma_allocate(Hd,nPar,Label='SG_Hd')
  call mma_allocate(dq,nPar,Label='SG_dq')
  ! point 1: C0. Cholesky/RI (Use_Pt): E and g from the point integrals (SO_Point_Ints, the
  ! surface of all points), the J^tu/K^tu of SO_Orbitals only for the prior diagonal (Orb_Precond)
  Use_Pt = SO_Point_Avail()
  if (Use_Pt) then
    call SO_Point_Ints(C0,FIx,FAx,PW)
  else
    call SO_FI_AO(C0,FIx)
  end if
  call SO_Orbitals(C0,FIx)
  call SO_Build_Eff()
  call Orb_Precond(nPar,Pp,Pq,IsA,Hd)
  Hd(:) = max(Hd(:),HdFloor)
  if (Use_Pt) then
    call SO_Orbitals_Point(C0,FIx,FAx,PW)
    call mma_deallocate(PW)
  end if
  nPt = 1
  Qp(:,1) = Zero
  Ep(1) = SO_Energy()
  call SO_Gradient(Gm)
  do i=1,nPar
    Gp(i,1) = Gm(Pp(i),Pq(i))
  end do
  ! parallel runs: the data of process 0 decide (module header)
  call Rank0_Bcast(Hd)
  call Rank0_Bcast(Ep(1))
  call Rank0_Bcast(Gp(:,1))
  call Rank0_Bcast(Cap)
  g1 = sqrt(sum(Gp(:,1)**2))
  E1 = Ep(1)
  iBest = 1
  EpsE = EpsE_Rel*max(One,abs(E1))
  nNoise = 0
  do k=1,MaxMicro
    Noise = (nPt >= 2) .and. (maxval(abs(Ep(1:nPt)-E1)) < EpsE)
    ! a failed RS-RFO step (RS_RFO, also inside GEK_Optimizer) is handled here (see Kriging_mod), like a singular fit
    RFO_NoAbort = .true.
    RFO_Failed = .false.
    if (Noise) then
      call BFGS_Step(nPar,nPt,Qp,Gp,Hd,dq)
      RFO_NoAbort = .false.
      call Rank0_Bcast(RFO_Failed)
      nNoise = nNoise+1
    else
      Fit_NoAbort = .true.
      Fit_Failed = .false.
      call GEK_Step(nPar,nPt,Qp,Gp,Ep,Hd,dq)
      Fit_NoAbort = .false.
      RFO_NoAbort = .false.
      call Rank0_Bcast(RFO_Failed)
      call Rank0_Bcast(Fit_Failed)
      if (Fit_Failed) then
        Fit_Failed = .false.
        RFO_Failed = .false.
        nSoft = nSoft+1
        write(u6,'(6X,A,I4,A,I3,A)') 'S-GEK orbital step, iteration',ITER,': singular GEK fit at',nPt, &
                                     ' points, best point taken'
        exit
      end if
    end if
    if (RFO_Failed) then
      RFO_Failed = .false.
      nSoft = nSoft+1
      nRFOFail = nRFOFail+1
      write(u6,'(6X,A,I4,A,I3,A)') 'S-GEK orbital step, iteration',ITER,': RS-RFO failure at',nPt, &
                                   ' points, best point taken'
      exit
    end if
    if (nPt == 1) then
      ! the first step (prior Newton) not larger than the super-CI step (max norm)
      gn = maxval(abs(dq))
      if (gn > Cap) dq(:) = dq(:)*(Cap/gn)
    end if
    call Rank0_Bcast(dq)
    nPt = nPt+1
    Qp(:,nPt) = Qp(:,nPt-1)+dq(:)
    call Point(C0,nPar,Pp,Pq,Qp(:,nPt),Use_Pt,Km,Cx,FIx,FAx,Gm,Ep(nPt),Gp(:,nPt))
    call Rank0_Bcast(Ep(nPt))
    call Rank0_Bcast(Gp(:,nPt))
    gn = sqrt(sum(Gp(:,nPt)**2))
    if (Ep(nPt) < Ep(iBest)) iBest = nPt
    if (IPRLOC(4) >= DEBUG) write(u6,'(1X,A,2I3,A,ES14.6,A,2ES11.3)') 'S-GEK micro: iteration, point',ITER,nPt,'  E-E1', &
                                                                      Ep(nPt)-E1,'  |g|, |dq|',gn,sqrt(sum(dq**2))
    if ((gn <= GFrac*g1) .or. (gn < 1.0e-10_wp)) exit
  end do
  ! all energies within round-off: the point with the smallest gradient (ties: the first)
  if (nPt >= 2) then
    if (maxval(abs(Ep(1:nPt)-E1)) < EpsE) then
      iBest = 1
      do i=2,nPt
        if (sum(Gp(:,i)**2) < sum(Gp(:,iBest)**2)) iBest = i
      end do
    end if
  end if
  if (IPRLOC(4) >= DEBUG) write(u6,'(1X,A,I4,A,I3,A,I3,A,ES12.4,A,2ES11.3,3(A,I5),A,I3)') 'S-GEK result: iteration',ITER, &
    '  points',nPt,'  best',iBest,'  E_best-E1',Ep(iBest)-E1,'  |g| first/best',g1,sqrt(sum(Gp(:,iBest)**2)), &
    '  active pairs',nAdd,'  redundant pairs',nRem,'  forbidden pairs',nFb,'  BFGS steps',nNoise
  ! the exact fixed-CI energy lowering of the step taken decides SX_SGEK_Defer
  ! (only above the round-off of the energy)
  ELower = E1-Ep(iBest)
  SX_SGEK_Defer = ELower > max(THRE,EpsE)
  ! kappa* -> X (other positions zero)
  X(:) = Zero
  do i=1,nPar
    X(KMap(i)) = Qp(i,iBest)
  end do
  call Rank0_Bcast(X)
  call mma_deallocate(Cx)
  call mma_deallocate(FIx)
  call mma_deallocate(FAx)
  call mma_deallocate(Gm)
  call mma_deallocate(Qp)
  call mma_deallocate(Gp)
  call mma_deallocate(Ep)
  call mma_deallocate(Hd)
  call mma_deallocate(dq)
  call mma_deallocate(Km)
  call mma_deallocate(KMap)
  call mma_deallocate(Pp)
  call mma_deallocate(Pq)
  call mma_deallocate(IsA)
  call SO_Dense_Free()
  call mma_deallocate(Dp)
  call mma_deallocate(Pcur)

end subroutine SX_SGEK_Step

!> E and the gradient at C0 exp(K(qq)) (K(p,q) = qq, K(q,p) = -qq for the
!> rotations Pp > Pq), the gradient in the frame of C0:
!> g = sum_j ad_K^j(G)/(j+1)!, G the gradient at the rotated orbitals (series
!> to relative 1e-17, at most 40 terms). Use_Pt: the point integrals
!> (SO_Point_Ints, Cholesky/RI), else SO_FI_AO + SO_Orbitals. Km, Cx, FIx,
!> FAx, Gm: work arrays.
subroutine Point(C0,nPar,Pp,Pq,qq,Use_Pt,Km,Cx,FIx,FAx,Gm,E,g)
  real(kind=wp), intent(in) :: C0(nTot2)
  integer(kind=iwp), intent(in) :: nPar, Pp(nPar), Pq(nPar)
  real(kind=wp), intent(in) :: qq(nPar)
  logical(kind=iwp), intent(in) :: Use_Pt
  real(kind=wp), intent(out) :: Km(nOrbT,nOrbT), Cx(nTot2), FIx(nTot1), FAx(nTot1), Gm(nOrbT,nOrbT), E, g(nPar)
  integer(kind=iwp) :: j, m
  real(kind=wp), allocatable :: PW(:), S(:,:), T(:,:), U(:,:)
  Km(:,:) = Zero
  do m=1,nPar
    Km(Pp(m),Pq(m)) = qq(m)
    Km(Pq(m),Pp(m)) = -qq(m)
  end do
  call SO_Exp_Rotate(C0,nOrbT,Km,One,Cx)
  if (Use_Pt) then
    call SO_Point_Ints(Cx,FIx,FAx,PW)
    call SO_Orbitals_Point(Cx,FIx,FAx,PW)
    call mma_deallocate(PW)
  else
    FAx(:) = Zero
    call SO_FI_AO(Cx,FIx)
    call SO_Orbitals(Cx,FIx)
  end if
  E = SO_Energy()
  call SO_Gradient(Gm)
  call mma_allocate(T,nOrbT,nOrbT,Label='SG_T')
  call mma_allocate(S,nOrbT,nOrbT,Label='SG_S')
  call mma_allocate(U,nOrbT,nOrbT,Label='SG_U')
  T(:,:) = Gm(:,:)
  S(:,:) = Gm(:,:)
  do j=1,40
    call DGEMM_('N','N',nOrbT,nOrbT,nOrbT,One,Km,nOrbT,T,nOrbT,Zero,U,nOrbT)
    call DGEMM_('N','N',nOrbT,nOrbT,nOrbT,-One,T,nOrbT,Km,nOrbT,One,U,nOrbT)
    T(:,:) = U(:,:)/real(j+1,kind=wp)
    S(:,:) = S(:,:)+T(:,:)
    if (maxval(abs(T)) <= 1.0e-17_wp*max(maxval(abs(S)),1.0e-300_wp)) exit
  end do
  do m=1,nPar
    g(m) = S(Pp(m),Pq(m))
  end do
  call mma_deallocate(T)
  call mma_deallocate(S)
  call mma_deallocate(U)
end subroutine Point

!> RAS/GAS: append the rotations between active orbitals t > u of the same
!> irrep in different RAS/GAS spaces (IZROT = 0; the super-CI path optimizes
!> them too: FOCK, SXHAM, ROTORB) to the list of Rotation_List (which has no
!> active-active pairs), marked as pairs with an active orbital (IsA: exact
!> prior diagonal). nAdd = number appended (0 for CASSCF: IZROT = 1 for all).
!> IZROT is indexed per irrep by ISTZ + (t-1)(t-2)/2 + u (as in FOCK).
subroutine Add_Active_Pairs(nPar,Pp,Pq,IsA,nAdd)
  integer(kind=iwp), intent(inout) :: nPar
  integer(kind=iwp), allocatable, intent(inout) :: Pp(:), Pq(:)
  logical(kind=iwp), intent(inout) :: IsA(nOrbT,nOrbT)
  integer(kind=iwp), intent(out) :: nAdd
  integer(kind=iwp) :: a0, gOff, iStZ, iSym, n, t, u
  integer(kind=iwp), allocatable :: NewP(:), NewQ(:)
  nAdd = 0
  iStZ = 0
  do iSym=1,nSym
    do t=2,nAsh(iSym)
      do u=1,t-1
        if (IZROT(iStZ+nTri_Elem(t-2)+u) == 0) nAdd = nAdd+1
      end do
    end do
    iStZ = iStZ+nTri_Elem(nAsh(iSym)-1)
  end do
  if (nAdd == 0) return
  n = nPar+nAdd
  call mma_allocate(NewP,n,Label='SG_NewP')
  call mma_allocate(NewQ,n,Label='SG_NewQ')
  NewP(1:nPar) = Pp(1:nPar)
  NewQ(1:nPar) = Pq(1:nPar)
  n = nPar
  iStZ = 0
  gOff = 0
  do iSym=1,nSym
    a0 = gOff+nFro(iSym)+nIsh(iSym)
    do t=2,nAsh(iSym)
      do u=1,t-1
        if (IZROT(iStZ+nTri_Elem(t-2)+u) /= 0) cycle
        n = n+1
        NewP(n) = a0+t
        NewQ(n) = a0+u
        IsA(a0+t,a0+u) = .true.
        IsA(a0+u,a0+t) = .true.
      end do
    end do
    iStZ = iStZ+nTri_Elem(nAsh(iSym)-1)
    gOff = gOff+nFro(iSym)+nOrb(iSym)
  end do
  call mma_deallocate(Pp)
  call mma_deallocate(Pq)
  call mma_allocate(Pp,n,Label='SO_Pp')
  call mma_allocate(Pq,n,Label='SO_Pq')
  Pp(:) = NewP(:)
  Pq(:) = NewQ(:)
  nPar = n
  call mma_deallocate(NewP)
  call mma_deallocate(NewQ)
end subroutine Add_Active_Pairs

!> Drop the rotations that are exactly redundant at fixed D: an active orbital
!> t with D_tt > 2 - 1e-10 against an inactive one, or with D_tt < 1e-10
!> against a secondary one (their X stays zero). On entry Pp, Pq hold n0
!> rotations, on exit the first nPar of them are kept; nRem = n0 - nPar.
subroutine Remove_Redundant(Dp,n0,Pp,Pq,nPar,nRem)
  real(kind=wp), intent(in) :: Dp(NACPAR)
  integer(kind=iwp), intent(in) :: n0
  integer(kind=iwp), intent(inout) :: Pp(n0), Pq(n0)
  integer(kind=iwp), intent(out) :: nPar, nRem
  integer(kind=iwp) :: i, ia, iSym, jOff, m, n, np, t, tg
  logical(kind=iwp) :: Ex
  integer(kind=iwp), allocatable :: Cls(:) ! 1 inactive, 2 active, 3 secondary, 0 frozen
  real(kind=wp), allocatable :: Docc(:)
  call mma_allocate(Cls,nOrbT,Label='SG_Cls')
  call mma_allocate(Docc,nOrbT,Label='SG_Docc')
  Cls(:) = 0
  Docc(:) = One
  t = 0
  jOff = 0
  do iSym=1,nSym
    Cls(jOff+nFro(iSym)+1:jOff+nFro(iSym)+nIsh(iSym)) = 1
    do tg=1,nAsh(iSym)
      ia = jOff+nFro(iSym)+nIsh(iSym)+tg
      Cls(ia) = 2
      Docc(ia) = Dp(t+nTri_Elem(tg)) ! D as in SXHAM: per irrep a packed triangle of the active block
    end do
    Cls(jOff+nFro(iSym)+nIsh(iSym)+nAsh(iSym)+1:jOff+nFro(iSym)+nOrb(iSym)) = 3
    t = t+nTri_Elem(nAsh(iSym))
    jOff = jOff+nFro(iSym)+nOrb(iSym)
  end do
  nRem = 0
  n = 0
  do m=1,n0
    Ex = .false.
    do i=1,2
      ia = merge(Pp(m),Pq(m),i == 1)
      np = merge(Pq(m),Pp(m),i == 1)
      if (Cls(ia) /= 2) cycle
      if ((Docc(ia) > Two-1.0e-10_wp) .and. (Cls(np) == 1)) Ex = .true.
      if ((Docc(ia) < 1.0e-10_wp) .and. (Cls(np) == 3)) Ex = .true.
    end do
    if (Ex) then
      nRem = nRem+1
    else
      n = n+1
      Pp(n) = Pp(m)
      Pq(n) = Pq(m)
    end if
  end do
  nPar = n
  call mma_deallocate(Cls)
  call mma_deallocate(Docc)
end subroutine Remove_Redundant

!> SUPSym: drop the rotations between orbitals with different supersymmetry
!> labels (IXSYM), which the super-CI path forbids (FOCK, SXHAM, ROTORB).
!> IXSYM runs over the basis functions per irrep (as in ROTORB), the global
!> orbital index of Pp, Pq over frozen + orbitals per irrep. On entry the
!> first nPar rotations are the candidates, on exit the first nPar are kept;
!> nFb = number dropped (0 without SUPSym: all labels are 0).
subroutine Remove_Forbidden(nPar,Pp,Pq,nFb)
  integer(kind=iwp), intent(inout) :: nPar, Pp(nPar), Pq(nPar)
  integer(kind=iwp), intent(out) :: nFb
  integer(kind=iwp) :: bOff, gOff, iSym, k, m, n
  integer(kind=iwp), allocatable :: Lab(:)
  call mma_allocate(Lab,nOrbT,Label='SG_Lab')
  bOff = 0
  gOff = 0
  do iSym=1,nSym
    do k=1,nFro(iSym)+nOrb(iSym)
      Lab(gOff+k) = IXSYM(bOff+k)
    end do
    bOff = bOff+nBas(iSym)
    gOff = gOff+nFro(iSym)+nOrb(iSym)
  end do
  n = 0
  do m=1,nPar
    if (Lab(Pp(m)) /= Lab(Pq(m))) cycle
    n = n+1
    Pp(n) = Pp(m)
    Pq(n) = Pq(m)
  end do
  nFb = nPar-n
  nPar = n
  call mma_deallocate(Lab)
end subroutine Remove_Forbidden

!> Orthonormal basis eb(:,1:mD) of the step subspace of the points 1..nPt:
!> the gradient and coordinate differences of consecutive points, the last
!> gradient and the last gradient over the prior diagonal, normalized; Gram-
!> Schmidt, each vector twice against the kept ones (in blocks), a vector
!> that is below 1e-17 in squared norm after a projection is dropped
subroutine Step_Subspace(nP,nPt,Q,Gr,Hd,eb,mD)
  integer(kind=iwp), intent(in) :: nP, nPt
  real(kind=wp), intent(in) :: Q(nP,nPt), Gr(nP,nPt), Hd(nP)
  real(kind=wp), intent(out) :: eb(nP,2*nPt)
  integer(kind=iwp), intent(out) :: mD
  integer(kind=iwp) :: i, j, k, l, nExp
  real(kind=wp) :: gg
  real(kind=wp), allocatable :: Ovl(:)
  nExp = 2*(nPt-1)+2
  j = 0
  do k=1,nPt-1
    j = j+1
    eb(:,j) = Gr(:,k+1)-Gr(:,k)
    j = j+1
    eb(:,j) = Q(:,k+1)-Q(:,k)
  end do
  eb(:,j+1) = Gr(:,nPt)
  eb(:,j+2) = Gr(:,nPt)/Hd(:)
  do i=1,nExp
    gg = sqrt(dot_product(eb(:,i),eb(:,i)))
    if (gg < 1.0e-18_wp) then
      eb(:,i) = Zero
    else
      eb(:,i) = eb(:,i)/gg
    end if
  end do
  call mma_allocate(Ovl,nExp,Label='SG_Ovl')
  j = 1
  do i=2,nExp
    do l=1,2
      call dgemv_('T',nP,j,One,eb,nP,eb(:,i),1,Zero,Ovl,1)
      call dgemv_('N',nP,j,-One,eb,nP,Ovl,1,One,eb(:,i),1)
      gg = dot_product(eb(:,i),eb(:,i))
      if (gg <= 1.0e-17_wp) exit
      eb(:,i) = eb(:,i)/sqrt(gg)
    end do
    if (gg <= 1.0e-17_wp) cycle
    j = j+1
    if (j < i) eb(:,j) = eb(:,i)
  end do
  call mma_deallocate(Ovl)
  mD = j
end subroutine Step_Subspace

!> The diagonal matrix Hd in the basis eb: Hp = eb^T Hd eb
subroutine Project_Diag(nP,mD,eb,Hd,Hp)
  integer(kind=iwp), intent(in) :: nP, mD
  real(kind=wp), intent(in) :: eb(nP,mD), Hd(nP)
  real(kind=wp), intent(out) :: Hp(mD,mD)
  integer(kind=iwp) :: i
  real(kind=wp), allocatable :: Tmp(:,:)
  call mma_allocate(Tmp,nP,mD,Label='SG_HdEb')
  do i=1,mD
    Tmp(:,i) = Hd(:)*eb(:,i)
  end do
  call dgemm_('T','N',mD,mD,nP,One,eb,nP,Tmp,nP,Zero,Hp,mD)
  call mma_deallocate(Tmp)
end subroutine Project_Diag

!> One S-GEK step from the points Q, gradients Gr, energies E (nPt, all in the
!> frame of C0, the reference is the last point) with the prior diagonal Hd:
!> GEK_Optimizer in the step subspace (Step_Subspace), bias from the current
!> length scale s = max(largest step, |g_n|/c_sec) as min(Bias, max(1e-8,
!> 0.6 Hmed (10 s)^2)), Hmed the median of the projected prior diagonal,
!> surrogate converged to 1e-2 of the RMS gradient. nPt = 1: the Newton step
!> with the prior. A singular fit returns a zero step and Fit_Failed (the
!> caller sets Fit_NoAbort), a failed RS-RFO step a zero step and RFO_Failed
!> (the caller sets RFO_NoAbort).
subroutine GEK_Step(nP,nPt,Q,Gr,E,Hd,dq)
  integer(kind=iwp), intent(in) :: nP, nPt
  real(kind=wp), intent(in) :: Q(nP,nPt), Gr(nP,nPt), E(nPt), Hd(nP)
  real(kind=wp), intent(out) :: dq(nP)
  integer(kind=iwp) :: i, mD
  real(kind=wp) :: BiasK, cS, dqdq, gg, gRms, Hmed, s, Save_H, SOFact
  character(len=6) :: UpMeth
  character :: Trunc
  real(kind=wp), allocatable :: dq_d(:), E_w(:), eb(:,:), g_d(:,:), H_d(:,:), q_d(:,:), rr(:), Tmp(:,:)

  if (nPt == 1) then
    dq(:) = -Gr(:,1)/Hd(:)
    return
  end if
  call mma_allocate(eb,nP,2*nPt,Label='SG_e')
  call Step_Subspace(nP,nPt,Q,Gr,Hd,eb,mD)
  call mma_allocate(q_d,mD,nPt+MaxNano,Label='SG_qd')
  call mma_allocate(g_d,mD,nPt+MaxNano,Label='SG_gd')
  call mma_allocate(H_d,mD,mD,Label='SG_Hd')
  call mma_allocate(dq_d,mD,Label='SG_dq')
  call mma_allocate(E_w,nPt+MaxNano,Label='SG_E')
  call mma_allocate(rr,mD,Label='SG_rr')
  q_d(:,:) = Zero
  g_d(:,:) = Zero
  call mma_allocate(Tmp,nP,nPt,Label='SG_Tmp')
  do i=1,nPt
    Tmp(:,i) = Q(:,i)-Q(:,nPt)
  end do
  call dgemm_('T','N',mD,nPt,nP,One,eb,nP,Tmp,nP,Zero,q_d,mD)
  call dgemm_('T','N',mD,nPt,nP,One,eb,nP,Gr,nP,Zero,g_d,mD)
  call mma_deallocate(Tmp)
  call Project_Diag(nP,mD,eb,Hd,H_d)
  do i=1,mD
    rr(i) = H_d(i,i)
  end do
  call Sort_Ascending(mD,rr)
  Hmed = rr((mD+1)/2)
  E_w(:) = Zero
  E_w(1:nPt) = E(1:nPt)
  s = Zero
  do i=1,nPt-1
    s = max(s,sqrt(sum((Q(:,i+1)-Q(:,i))**2)))
  end do
  gg = sum((Q(:,nPt)-Q(:,nPt-1))**2)
  cS = dot_product(Gr(:,nPt)-Gr(:,nPt-1),Q(:,nPt)-Q(:,nPt-1))/max(gg,1.0e-300_wp)
  if (cS > Zero) s = max(s,sqrt(sum(Gr(:,nPt)**2))/cS)
  BiasK = min(Bias,max(1.0e-8_wp,0.6_wp*Hmed*(Ten*s)**2))
  SOFact = merge(One,1.0e4_wp,Half*maxval(abs(Gr(:,nPt))) < SORange_BLB)
  gRms = sqrt(sum(g_d(:,nPt)**2)/real(mD,kind=wp))
  ! GEK_Optimizer settings for this call, restored after it
  Save_H = H_min_l
  H_min_l = H_Min_GEK
  if (gRms > Zero) ThrGrd_GEK = 1.0e-2_wp*gRms
  dq_d(:) = Zero
  Trunc = 'N'
  call GEK_Optimizer(mD,nPt,MaxNano,q_d,g_d,dq_d,E_w,H_d,dqdq,Trunc,UpMeth,SOFact,BiasK)
  ThrGrd_GEK = 1.0e-7_wp
  H_min_l = Save_H
  dq(:) = Zero
  do i=1,mD
    dq(:) = dq(:)+dq_d(i)*eb(:,i)
  end do
  call mma_deallocate(eb)
  call mma_deallocate(q_d)
  call mma_deallocate(g_d)
  call mma_deallocate(H_d)
  call mma_deallocate(dq_d)
  call mma_deallocate(E_w)
  call mma_deallocate(rr)
end subroutine GEK_Step

!> Step when the energies of the points are round-off (they cannot fit a
!> surrogate): in the step subspace of GEK_Step, BFGS updates of the projected
!> prior with the pairs of consecutive points (a pair with s.y <= 0 skipped),
!> one RS_RFO step with GEK_Optimizer's first step bound 0.1 SOFact (a
!> failed one: zero step and RFO_Failed; the caller sets RFO_NoAbort).
!> nPt = 1: the Newton step with the prior.
subroutine BFGS_Step(nP,nPt,Q,Gr,Hd,dq)
  integer(kind=iwp), intent(in) :: nP, nPt
  real(kind=wp), intent(in) :: Q(nP,nPt), Gr(nP,nPt), Hd(nP)
  real(kind=wp), intent(out) :: dq(nP)
  integer(kind=iwp) :: ii, kk, ll, mD
  real(kind=wp) :: dqHdq, sBs, SOFact, StepMax, sy
  character(len=6) :: UpMeth
  character :: Trunc
  real(kind=wp), allocatable :: B(:,:), Bs(:), dqd(:), eb(:,:), gd(:), sv(:), yv(:)
  real(kind=wp), parameter :: Thr_RS = 1.0e-7_wp
  if (nPt == 1) then
    dq(:) = -Gr(:,1)/Hd(:)
    return
  end if
  call mma_allocate(eb,nP,2*nPt,Label='SG_e')
  call Step_Subspace(nP,nPt,Q,Gr,Hd,eb,mD)
  call mma_allocate(B,mD,mD,Label='SG_B')
  call mma_allocate(sv,mD,Label='SG_s')
  call mma_allocate(yv,mD,Label='SG_y')
  call mma_allocate(Bs,mD,Label='SG_Bs')
  call mma_allocate(gd,mD,Label='SG_g')
  call mma_allocate(dqd,mD,Label='SG_dqd')
  call Project_Diag(nP,mD,eb,Hd,B)
  do ii=1,mD
    gd(ii) = sum(Gr(:,nPt)*eb(:,ii))
  end do
  do kk=1,nPt-1
    do ii=1,mD
      sv(ii) = sum((Q(:,kk+1)-Q(:,kk))*eb(:,ii))
      yv(ii) = sum((Gr(:,kk+1)-Gr(:,kk))*eb(:,ii))
    end do
    sy = dot_product(sv,yv)
    if (sy <= Zero) cycle
    do ii=1,mD
      Bs(ii) = dot_product(B(ii,:),sv)
    end do
    sBs = dot_product(sv,Bs)
    do ii=1,mD
      do ll=1,mD
        B(ii,ll) = B(ii,ll)-Bs(ii)*Bs(ll)/sBs+yv(ii)*yv(ll)/sy
      end do
    end do
  end do
  SOFact = merge(One,1.0e4_wp,Half*maxval(abs(Gr(:,nPt))) < SORange_BLB)
  StepMax = 0.1_wp*SOFact
  dqHdq = Zero
  Trunc = ' '
  ! RS_RFO takes the force (minus the gradient)
  gd(:) = -gd(:)
  call RS_RFO(B,gd,mD,dqd,UpMeth,dqHdq,StepMax,Trunc,Thr_RS)
  dq(:) = Zero
  do ii=1,mD
    dq(:) = dq(:)+dqd(ii)*eb(:,ii)
  end do
  call mma_deallocate(eb)
  call mma_deallocate(B)
  call mma_deallocate(sv)
  call mma_deallocate(yv)
  call mma_deallocate(Bs)
  call mma_deallocate(gd)
  call mma_deallocate(dqd)
end subroutine BFGS_Step

!> a(1:m) in ascending order (insertion sort; m is small)
subroutine Sort_Ascending(m,a)
  integer(kind=iwp), intent(in) :: m
  real(kind=wp), intent(inout) :: a(m)
  integer(kind=iwp) :: i, j
  real(kind=wp) :: t
  do i=2,m
    t = a(i)
    j = i-1
    do while (j >= 1)
      if (a(j) <= t) exit
      a(j+1) = a(j)
      j = j-1
    end do
    a(j+1) = t
  end do
end subroutine Sort_Ascending

end module SX_SGEK
