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
! complement (UDL partitioning, P.-A. Malmqvist); the default solver (keyword FULLpcg switches it off). Used for
! the amplitude equation (PCG) and for the lambda equation of the analytic gradients (PCG_RES); the PCG iterations
! are in PCG_Iterate.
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
! Vectors (EQSOLV names; no vectors beyond those of the standard PCG, except two with the SGS preconditioner, below):
!   iVecX   solution; R part from the iterations, H part from the back substitution
!   iVecR   residual; its H part holds Y_H = D_H^-1 B_H during the iterations and is zero at the end
!   iVecC   search direction (R part only)
!   iVecC2  S*p and preconditioned residual (R part); its H part is the scratch for H_HR*p when the in-core
!           scratch (Sigma_Passes, Sgm_HCore_*) does not fit in memory
! Between Schur_Setup and Schur_Finish the vector utilities PSCAVEC, PLCVEC, POVLVEC, PRESDIA and PSGMDIA
! are restricted to cases 1-11 (EQSOLV iVecCaseLo, iVecCaseHi), so the iterations never touch case H.
!
! SGS preconditioner (keyword SGSPrec, Schur_SGS_Begin): instead of D_R^-1, the symmetric Gauss-Seidel preconditioner
! in case order M = (D+L) D^-1 (D+L^T) of the reduced system, with Eisenstat's trick, so that one iteration costs
! about one Schur_Sigma; two more vectors (9, 10 on LURHS). The equations and ThrConv are unchanged; the solver stops
! on the true residual. Not used (D_R^-1 instead) if the diagonal is not positive.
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
! the end of the amplitude equation therefore keeps b_H.x_H per block for HCOUP (Schur_H_Coup_Dot).
!
! Two in-core copies of case H suffice also for gradients and properties: the scratch, and the copy that holds b_H
! during the amplitude equation (lgBH). At the end of the amplitude equation the case-H parts of the energy, the
! norm, the variational energy (Schur_H_Dots), of the multi-state couplings and of the denominator report are formed
! from b_H and x_H (Direct_Solution); with DirectH_Keep that copy then receives x_H, and its handles move to lgXH
! (Move_H), otherwise it is freed. A copy is read only through Held, which aborts if it is not allocated.
!
! Single-state analytic gradients with direct case H (DirectH_Grad): x_H is kept in lgXH after the amplitude
! equation. The lambda equation is set up in memory (Schur_Lambda_RHS) and solved with the same Schur solver. Its
! case-H right-hand side g_H = 2 (D0_H - D_H) x_H (times the factor of Schur_H_Scale for multi-state gradients) is
! formed from lgXH in the scratch, and formed again in the same way for the back substitution (Lambda_GH) instead
! of being kept; afterwards the in-core scratch holds lambda_H. The gradient code reads case H
! through RHS_READ as before: for the vectors registered here (Schur_H_Read) the block is copied from memory
! instead of the disk. DENS forms T + lambda/2 in memory (Schur_H_Add_Lambda). Direct case H then lasts until
! the last OLagNS call in DENS, the last reader of case H, which frees it (Schur_DirectH_End with Defer_Report);
! the call of CASPT2 after the properties of the state then only reports CASPT2_HDIRECT.
!
! Properties of an energy calculation (PROP, also with DENS; DirectH_Keep without DirectH_Grad): x_H is kept in
! lgXH in the same way, and the density code reads it through RHS_READ. The exact density (DENS) uses the
! copies of the vectors on LUSOLV (PCOLLVEC), which then have no case H; MKWWOPH takes it from memory.
! LUSOLV holds no case H when it is in memory; MKWWOPH is its only case-H reader.
!
! Multi-state gradients (two passes, CASPT2 and GradLoop): the first pass is an energy run with direct case H
! that also requires memory for the two copies of the second pass (or, with HDCHunks, for the chunks of a gradient),
! so that both passes are direct or both use the disk; with HDCHunks one pass may keep whole blocks and the other
! chunks (the free memory differs), which the second pass allows, as it uses nothing of case H of the first. Its
! amplitudes are saved on LUGRAD without case H (SavGradParams, flag EQSOLV HNotSaved).
! The second pass reads x_R back, regenerates x_H = -D_H^-1 (b_H + H_HR x_R) after the RHS (Schur_XH_Regen,
! the same operations as the back substitution) and continues as a single-state gradient, with the
! multi-state terms of CASPT2_Res (Schur_H_Scale) and DENS (Schur_H_MS_Lambda) applied in memory; MS_STRANS
! adds nothing to case H, and DerHeffX takes b_H.x_H (Schur_H_Coup_Dot). If the second pass cannot keep
! case H in memory after all (e.g. a later CASPT2 call for another root or a NAC with less memory), it stops.
! Nonadiabatic couplings (NAC) use the same two passes; their CSF term zeroes a vector (DENS), registered as a
! zero case-H source, whose case H is otherwise only touched by MS_STRANS.
!
! Direct case H in chunks (DirectH_Chunks): for energies (also MS, XMS, RMS, XDW; not with PROP) with the
! RHSALL2 builder (RI/CD integrals, not RHSDirect or the striped builder), when two copies of case H do not fit in
! memory (or in the limit set by HDMAx), case H is split into chunks, column ranges (iSym, iCase, jLo:jHi) of its
! blocks, grouped into batches of which three arrays (b_H, x_H and a temporary for the denominator products at the end
! of the solve) fit in memory together (Chunk_Plan; the smallest chunk is one column, and if that does not fit
! either, case H stays on disk). The in-core scratch then holds one batch at a time (Load_Batch), and
! every operation on case H loops over the batches, forming b_H of a batch from the Cholesky vectors each time
! (Form_BH: RHSALL2 for case H only, restricted to the chunks):
!   Schur_Setup   B'_R = B_R - H_RH D_H^-1 B_H, batch by batch (Chunk_RHS; RHSALL2 left case H out);
!   Schur_Sigma   the R-R passes once, then per batch the R -> H pass, -D_H^-1, and the H -> R pass;
!   Schur_Finish  per batch x_H = -D_H^-1 (b_H + H_HR x_R), and from b_H and x_H at once the case-H parts of the
!                 energy, the norm and the variational energy (HDotKeep, for Schur_H_Dots), b_H.x_H per block for the
!                 multi-state couplings (HDotBX), and the case-H entries of the denominator report (H0Spct_Mod)
!                 (Chunk_Solution; Schur_Diag the same without H_HR x_R for MAXIter 0).
! Nothing of case H is kept after the solve. The results equal those with whole blocks up to the order of the sums
! over the chunks.
!
! Analytic gradients in chunks (keyword HDCHunks; DirectH_Chunks with DirectH_Grad; serial, the RHSALL2 builder, MAXIter
! > 0, not PROP; also MS/XMS/RMS/XDW and NAC; Grad_Chunkable): nothing of case H is kept either. The amplitude equation
! is solved as above. The lambda equation is set up batch by batch: its right-hand side (Lambda_RHS_Chunks) forms x_H of
! each batch again, as the back substitution formed it, for the H -> R term; its reduced right-hand side (Chunk_RHS)
! forms g_H = 2 (D0_H - D_H) x_H of each batch from x_H formed again; lambda_H is not formed at the end of the solve.
! The readers of case H in the gradient code form x_H and lambda_H of a batch again when they need them (Schur_H_Get,
! between Schur_H_Get_Begin and Schur_H_Get_Free, the same operations as the back substitutions) and add the
! contributions of the batch, with sums in another order than with whole blocks: TRDNS2D    the virtual part per batch,
! the inactive part (which couples columns of different batches) over all pairs of batches p <= q, both forms of the
! densities (imaginary shift, sigma-p) per pair (TRDNS2D_H); TRDNS2O    per batch, the blocks of the cases coupled to
! case H (D, E, G) read again per batch (TRDNS2O_H, OFFDNS with the columns of the batch); SIGDER     per batch, into
! accumulators of the sigma blocks of cases D, E and G, for each of its two loops (SIGDER_H); OLagNS_RI  per batch, into
! the D vectors of the Cholesky vectors (Inactive,Virtual), before the loop over the groups of batches of Cholesky
! vectors (OLagNS_RI_HPass). Multi-state gradients and NAC in chunks: the first pass solves the amplitude equation in
! chunks as above (energies); the second pass forms nothing at Schur_XH_Regen. Its lambda equation takes the factor of
! Schur_H_Scale (VECROT of the state) on g_H per batch (Chunk_RHS, Schur_H_Get), as Lambda_GH does with whole blocks;
! b_H.x_H per block for DerHeffX (HDotBX) is summed over the batches when the right-hand side of the lambda equation
! forms x_H again (Lambda_RHS_Chunks, H_Batches). TRDNS2D, TRDNS2O and SIGDER run as for one state, with the factor of T
! of the state. Before OLagNS_RI, DENS overwrites lambda (iVecR) with R' = a x_R + b lambda_R (PLCVEC; Schur_H_MS_Lambda
! records a, b, MSComb): Schur_H_Get then forms a x_H + b lambda_H = -D_H^-1 (a b_H + b g_H + H_HR R') per batch (one
! pass, as for lambda_H; x_H and lambda_H are formed with the same D_H, so the combination is linear), which
! OLagNS_RI_HPass takes. Memory, within the limit: NArrGrad arrays of the size of a batch, and the accumulators of
! SIGDER (Sigder_Acc_Size): sum over the blocks (iSym,iCase) of the cases 1-11 that case H couples to (D, E, G) of
! nASup*nISup + max(1,Cpl_N1) reals, whole blocks whatever the batches; they set the smallest limit with which a
! gradient can use chunks. Cost besides that with whole blocks, with n batches and B the work of forming one batch again
! (RHSALL2 for case H only and one R -> H pass, plus one more R -> H pass for lambda_H): the lambda equation 2 n B, plus
! per iteration the work per batch of the amplitude equation; TRDNS2D n(n+1)/2 B; TRDNS2O n B and n more reads of the
! blocks of D, E and G per loop; SIGDER 2 n B and the same reads; OLagNS_RI n B, n more reads of the Cholesky vectors
! (Inactive,Virtual) and 2(n-1) of their D vectors (per symmetry of the Cholesky vectors).

use EQSOLV, only: Cpl_Code, HNotSaved, HOnDisk, iCaseH1, iCaseH2, iCaseRL, IDBMAT, iRHS, iVecC, iVecC2, iVecCaseHi, iVecCaseLo, &
                  iVecR, iVecX, MODVEC, NLSTOT
use INPUTDATA, only: Input
#ifdef _MOLCAS_MPP_
use Para_Info, only: Is_Real_Par, nProcs
#endif
use caspt2_global, only: do_csf, do_grad, imag_shift, iPrGlb, iStpGrd, LISTS, LUSBT, nAmp_OLagNS, nStpGrd, real_shift, &
                         sigma_p_epsilon
use caspt2_module, only: CPUSGM, HZERO, IfChol, IFMSCOUP, IFPROP, MaxIt, MxCase, nASup, nCases, nInDep, nISup, nSym, RHSDIRECT, &
                         rNorm, ThrConv, TIOSGM
use Case_Pairs, only: Cpl_Block, Cpl_N1
use Fockof, only: FIT_Full
use Sigma_Passes, only: HInCore, iVecHCore, Sgm_Fock_Free, Sgm_Fock_Setup, Sgm_HCore_Alloc, Sgm_HCore_Alloc_Chunk, &
                        Sgm_HCore_Block, Sgm_HCore_Cols, Sgm_HCore_Free, Sgm_HCore_Resdia, Sgm_HCore_Zero, Sgm_Init, Sgm_Lower, &
                        Sgm_Sigma, Sgm_Upper
use H0Spct_Mod, only: H0Spct_Keep_Begin, H0Spct_Keep_Block, H0Spct_Keep_Free
use Vec_Backup, only: BackupVecs
use IO_Stamp_Mod, only: IO_Stamp, nHTotal
use PrintLevel, only: DEBUG, TERSE, USUAL, VERBOSE
use stdalloc, only: mma_allocate, mma_deallocate, mma_maxDBLE
use Constants, only: Zero, One, Two, Three
use Definitions, only: wp, iwp, u6

implicit none
private

! Selectors of Schur_H_Dots: b_H.x_H, x_H.x_H, x_H.D_H x_H (D_H with the shifts), x_H.D0_H x_H (D0_H without them)
integer(kind=iwp), parameter, public :: HDot_BX = 1, HDot_XX = 2, HDot_XDX = 3, HDot_XD0X = 4
! and b_H.b_H (for the check print at level DEBUG, Print_H_Dots)
integer(kind=iwp), parameter :: HDot_BB = 5
! Source of a case-H block in memory (Schur_H_Read, Schur_H_Src): none (a read aborts), x_H (lgXH), the in-core
! scratch (lambda_H), zero (the vector was zeroed, RHS_ZERO)
integer(kind=iwp), parameter, public :: HSrc_None = 0, HSrc_X = 1, HSrc_Lambda = 2, HSrc_Zero = 3
! Highest vector number on LURHS
integer(kind=iwp), parameter :: MxVec = 10
! Scratch vectors of the SGS preconditioner (keyword SGSPrec, Schur_SGS_Begin; opened by OpnFls_CASPT2 only then)
integer(kind=iwp), parameter :: iVecSC = 9, iVecSW = 10
! HDIRect needs DirectH_MemFactor x |H| reals per in-core copy of case H (two copies: the scratch, and b_H or x_H),
! leaving at least half of the memory for the rest (RHS construction, sigma, per-block temporaries)
integer(kind=iwp), parameter :: DirectH_MemFactor = 2
! Number of in-core copies of case H with whole blocks (the scratch, and b_H or x_H)
integer(kind=iwp), parameter :: NCopy = 2
! Arrays of the size of a batch for gradients in chunks: two held by the TRDNS2D pair driver (batch p), and while a
! batch q is formed again (Schur_H_Get) x_H(q) (lgXC), lambda_H(q) (the scratch) and the temporary of GH_Blocks
integer(kind=iwp), parameter :: NArrGrad = 5
! Size of one real number in GB, the factor for a percentage, and reals per MB (HDMAx)
real(kind=wp), parameter :: GB_per_Real = 8.0e-9_wp, Percent = 100.0_wp, Reals_per_MB = 131072.0_wp

! Handles (RHS_ALLO) of the in-core copy of b_H (until the end of the amplitude equation) and of x_H (after it, with
! DirectH_Keep: the same arrays, moved by Move_H) with DirectH; 0 for empty blocks and while not held
integer(kind=iwp) :: lgBH(8,iCaseH1:iCaseH2) = 0, lgXH(8,iCaseH1:iCaseH2) = 0
! With DirectH_Chunks and DirectH_Grad: handles of x_H of the chunks of the batch formed again by Schur_H_Get (0: none)
integer(kind=iwp) :: lgXC(8,iCaseH1:iCaseH2) = 0
! With DirectH_Chunks and DirectH_Grad, during the lambda equation: the vector with the amplitudes T (SR basis), from
! which x_H is formed again for the case-H right-hand side g_H (set by Schur_Lambda_RHS)
integer(kind=iwp) :: iVecTSR = 0
! With DirectH_Chunks and DirectH_Grad, between Schur_H_Get_Begin and Schur_H_Get_Free: the vector with lambda, in the
! contravariant standard representation (0: x_H only), and its SR form kept for the end (BackupVecs)
integer(kind=iwp) :: iVecLC = 0
! Case-H source in memory of each vector (HSrc_*), used by Schur_H_Read
integer(kind=iwp) :: HSrc(MxVec) = HSrc_None
! SGS preconditioner (Schur_SGS_*): checks of the true residual so far, and the last true residual norm
integer(kind=iwp) :: nTrueSGS = 0
real(kind=wp) :: RTrueSGS = Zero
! Case-H blocks read or written on disk (IO_Stamp_Mod nHTotal) at Schur_DirectH_Begin
integer(kind=iwp) :: nHTotal0 = 0
! Direct case H in chunks (DirectH_Chunks, see the header; set by Schur_DirectH_Begin): Chunk(1:5,i) = iSym, iCase, jLo,
! jHi and batch of chunk i, nChunk chunks in nBatch batches
integer(kind=iwp) :: nBatch = 0, nChunk = 0
integer(kind=iwp), allocatable :: Chunk(:,:)
! HDotBX: with DirectH, kept at the end of the amplitude equation for the multi-state couplings (HCOUP), b_H.x_H per
! block; HDotWW: in parallel runs, for the exact density (TRDTMP), the case-H term of MKWWOPH per block, formed by all
! processes (Schur_H_WW_Prepare), since MKWWOPH runs on the master process only
real(kind=wp) :: HDotBX(8,iCaseH1:iCaseH2) = Zero, HDotWW(8,iCaseH1:iCaseH2) = Zero
! With DirectH: the case-H dot products per block (selectors HDot_*), formed at the end of the amplitude equation
! (Direct_Solution, or with DirectH_Chunks Chunk_Solution), for Schur_H_Dots. HDotKeep holds the amplitude equation;
! nothing reads it after the lambda equation or in pass 2.
real(kind=wp) :: HDotKeep(8,iCaseH1:iCaseH2,HDot_BX:HDot_BB) = Zero
! With iVecLC (see above): the SR form of lambda, kept for Schur_H_Get_Free
real(kind=wp), allocatable :: LamKeep(:)
! Factor of the case-H right-hand side of the lambda equation (Schur_H_Scale, multi-state gradients), applied again
! by Lambda_GH when LamHScaled
real(kind=wp) :: LamHFact = One
logical(kind=iwp) :: LamHScaled = .false.
! (with LamKeep: whether lambda was given in the contravariant representation)
logical(kind=iwp) :: LamInC = .false.
! With DirectH_Chunks and DirectH_Grad, multi-state (set by Schur_H_MS_Lambda in DENS, reset by Schur_DirectH_Begin and
! Schur_DirectH_End): iVecR holds R' = MSCombA x_R + MSCombB lambda_R (PLCVEC), not lambda, and Schur_H_Get forms
! MSCombA x_H + MSCombB lambda_H of a batch in place of lambda_H (see there), which its reader then takes as it is
! (OLagNS_RI_HPass)
real(kind=wp) :: MSCombA = Zero, MSCombB = Zero
logical(kind=iwp), protected :: MSComb = .false.
! Whether HDotBX and HDotWW are set (until the next Schur_DirectH_Begin)
logical(kind=iwp) :: HDotBX_Set = .false., HDotWW_Set = .false.
! CASPT2_HDIRECT not yet reported: the in-core copies were freed early (DENS, Schur_DirectH_End with Defer_Report), the
! report follows at the next Schur_DirectH_End (CASPT2, after PRPCTL), at the same place in the output as before
logical(kind=iwp) :: HReport = .false.
! Direct case H is active (set by Schur_DirectH_Begin, reset by Schur_DirectH_End); DirectH_Chunks: in chunks;
! DirectH_Grad: also for the analytic gradient of the state; DirectH_Keep: x_H is kept (lgXH) after the amplitude
! equation, for a gradient until the last OLagNS call in DENS, for properties (PROP) until CASPT2 calls
! Schur_DirectH_End after PRPCTL
logical(kind=iwp), protected :: DirectH = .false., DirectH_Chunks = .false., DirectH_Grad = .false., DirectH_Keep = .false.

public :: DirectH, DirectH_Chunks, DirectH_Grad, DirectH_Keep, MSComb, Schur_Diag, Schur_DirectH_Begin, Schur_DirectH_End, &
          Schur_Finish, Schur_H_Add_Lambda, Schur_H_Chunk, Schur_H_Chunk_Vec, Schur_H_Coup_Dot, Schur_H_Dots, Schur_H_Get, &
          Schur_H_Get_Begin, Schur_H_Get_Free, Schur_H_Handle, Schur_H_MS_Lambda, Schur_H_nBatch, Schur_H_Read, Schur_H_Reserve, &
          Schur_H_Scale, Schur_H_Src, Schur_H_WW_Dot, Schur_H_WW_Prepare, Schur_Lambda_RHS, Schur_Setup, Schur_SGS_Apply, &
          Schur_SGS_Begin, Schur_SGS_End, Schur_SGS_True, Schur_Sigma, Schur_XH_Regen, Sigder_Acc_Size

contains

subroutine Schur_Setup(IVECT,Lambda)
  ! Set up the reduced system: iVecR := B in all cases, then Y_H = D_H^-1 B_H in its H part and the reduced
  ! right-hand side B'_R = B_R - H_RH Y_H in its R part; start vector iVecX_R := D_R^-1 B'_R. Allocates the
  ! in-core H scratch if it fits, and leaves the vector utilities restricted to cases 1-11.
  ! IVECT   in  scratch vector of the solver (its H part is the H_HR*p scratch if that is not in core)
  ! Lambda  in  the lambda equation is solved

  ! With DirectH, b_H is taken from the in-core scratch (RHSALL2) and copied to lgBH (the lambda equation: g_H, not
  ! kept, see Lambda_GH); Y_H stays in memory. With DirectH_Chunks, b_H is formed batch by batch (Chunk_RHS).

  integer(kind=iwp), intent(in) :: IVECT
  logical(kind=iwp), intent(in) :: Lambda
  real(kind=wp) :: OVLAPS(0:8,0:MxCase)

  call Schur_Print_Sizes()
  if (DirectH_Chunks) then
    call SetRange(1,iCaseRL)
    call PLCVEC(-One,Zero,iRHS,iVecR)
    call Chunk_RHS(iVecR,Lambda)
  else if (DirectH) then
    call SetRange(1,iCaseRL)
    call PLCVEC(-One,Zero,iRHS,iVecR)
    if (.not. Lambda) call Copy_H(lgBH,.true.)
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
    if (DirectH_Chunks) then
      write(u6,'(1x,a,i0,a,i0,a)') '  Case H in memory in ',nChunk,' chunks (',nBatch,' batches), formed again in each pass'
    else if (HInCore) then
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
  ! With DirectH: x_H = -D_H^-1 (b_H + H_HR x_R) in the in-core scratch, from the copy of b_H (the lambda
  ! equation: g_H formed again from x_H, Lambda_GH); nothing of case H on disk, the scratch is kept (Schur_DirectH_End
  ! frees it) and the utilities stay restricted to cases 1-11, see Direct_Solution.
  ! With DirectH_Chunks: the same batch by batch, keeping only the dot products (Chunk_Solution).
  ! IVECT   in  scratch vector of the solver
  ! Lambda  in  the lambda equation was solved

  integer(kind=iwp), intent(in) :: IVECT
  logical(kind=iwp), intent(in) :: Lambda
  real(kind=wp) :: OVLAPS(0:8,0:MxCase)

  if (DirectH_Chunks) then
    call IO_Stamp('Schur iterations')
    ! Lambda equation: nothing is kept; its readers form lambda_H again batch by batch (Schur_H_Get)
    if (Lambda) return
    call Chunk_Solution(.true.)
    call IO_Stamp('Schur back substitution')
    return
  else if (DirectH) then
    call IO_Stamp('Schur iterations')
    if (Lambda) then
      call Lambda_GH()
    else
      call Copy_H(lgBH,.false.)
    end if
    call Schur_HR(iVecX,iVecHCore,.false.)
    call Sgm_HCore_Resdia(-One)
    ! The case-H entries of the denominator report (amplitude equation only)
    if (.not. Lambda) then
      call H0Spct_Keep_Begin()
      call Keep_Spct()
    end if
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
  ! With DirectH (whole blocks), once the in-core scratch holds the solution x_H (or lambda_H): for the amplitude
  ! equation, b_H in lgBH, keep the case-H dot products (HDotKeep for Schur_H_Dots, HDotBX for the multi-state
  ! couplings); then with DirectH_Keep move x_H into the copy of b_H (Move_H, now lgXH) and register it as case H of
  ! iVecX, iVecC and iVecC2, else free the copy of b_H. After the lambda equation register lambda_H (the scratch) as
  ! case H of iVecX.
  ! Lambda  in  the lambda equation was solved

  logical(kind=iwp), intent(in) :: Lambda

  if (Lambda) then
    call Schur_H_Src(iVecX,HSrc_Lambda)
    return
  end if
  HDotKeep(:,:,:) = Zero
  HDotBX(:,:) = Zero
  call Keep_Dots()
  HDotBX_Set = .true.
  if (DirectH_Keep) then
    call Move_H()
    call Schur_H_Src(iVecX,HSrc_X)
    call Schur_H_Src(iVecC,HSrc_X)
    call Schur_H_Src(iVecC2,HSrc_X)
  else
    call Free_H(lgBH)
  end if

end subroutine Direct_Solution

subroutine Schur_Diag(Lambda)
  ! With DirectH and MAXIter 0 (PCG_Iterate: the diagonal approximation X = D^-1 (-RHS), no Schur solver): the
  ! case-H part in memory, x_H = -D_H^-1 b_H with b_H (RHSALL2, or the lambda right-hand side) in the in-core
  ! scratch, element by element as PSCAVEC(-One) and PRESDIA; b_H (not g_H) is kept in lgBH. Then as
  ! Schur_Finish; with DirectH_Chunks batch by batch (Chunk_Solution). (With MAXIter 0, H0 is its diagonal also
  ! in the sigma operations, see Sgm_Sigma and Schur_Sigma.)
  ! Lambda  in  the lambda equation is solved

  logical(kind=iwp), intent(in) :: Lambda

  if (.not. DirectH) return
  if (DirectH_Chunks) then
    call Chunk_Solution(.false.)
  else
    if (.not. Lambda) call Copy_H(lgBH,.true.)
    call Sgm_HCore_Resdia(-One)
    if (.not. Lambda) then
      call H0Spct_Keep_Begin()
      call Keep_Spct()
    end if
    call Direct_Solution(Lambda)
  end if
  call IO_Stamp('Diagonal approximation, case H in memory')

end subroutine Schur_Diag

subroutine Schur_Sigma(IVEC,JVEC,RROnly)
  ! JVEC_R := S IVEC_R, S = H_RR - H_RH D_H^-1 H_HR, in one sweep over the couplings, i.e. at the cost of one
  ! SIGMA_CASPT2: the diagonal; the upper pass (R -> R into JVEC, R -> H into the H scratch, whose old content
  ! is not read); one lower pass with the R sources from IVEC and the H sources from the scratch, multiplied
  ! in memory by -D_H^-1. The scratch is in core if allocated, else the H part of JVEC: case H is then
  ! written once and read once. The H parts of IVEC and JVEC are otherwise not referenced. With DirectH_Chunks the
  ! R-R passes come first, and then the passes through case H batch by batch.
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
  else if (DirectH_Chunks) then
    ! The R-R passes once, then the passes through case H batch by batch
    call Sgm_Upper(One,IVEC,JVEC,1,iCaseRL,JVEC)
    call Sgm_Lower(One,IVEC,JVEC,1,iCaseRL)
    call H_Batches(IVEC,JVEC,One,.false.)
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
  ! Decide whether case H is handled directly (keyword HDIRect, sets DirectH) and if so prepare it; called by EQCTL2
  ! before the right-hand side is formed. Direct case H needs the Schur solver (not FULLpcg; any integrals and any
  ! parallel RHS builder: the RHS of case H is formed in memory by RHSALL2, RHSALL2_STRIPED, RHSOD or MKRHSH), an energy
  ! (also with densities and properties), an analytic gradient or nonadiabatic couplings, and memory for two copies of
  ! case H (the scratch, and b_H or x_H), at most HDMAx MB per process; for energies without properties and for
  ! serial gradients (Grad_Chunkable), case H may also be split into chunks of which the arrays of a batch
  ! fit (DirectH_Chunks, see the header); otherwise
  ! the standard storage is used and a message says why. In the second pass of a multi-state gradient (iStpGrd = 2) it
  ! is direct exactly if the first pass did not save x_H (EQSOLV HNotSaved); if it cannot be, it stops. With DirectH the
  ! in-core case-H scratch (zeroed, for b_H) and the copy lgBH are allocated, and the vector utilities are restricted to
  ! cases 1-11. In parallel runs the copies are global arrays, allocated in addition to MOLCAS_MEM.

  use SC_NEVPT2, only: do_FIC

  integer(kind=iwp) :: iC, iCase, iSym, MaxMem, NH, NHr, NPr
  real(kind=wp) :: HMem(1)
  logical(kind=iwp) :: Chunks, GradRun, Keep
  character(len=120) :: Why

  DirectH = .false.
  DirectH_Grad = .false.
  DirectH_Keep = .false.
  HOnDisk = .true.
  HSrc(:) = HSrc_None
  HDotBX_Set = .false.
  HDotWW_Set = .false.
  MSComb = .false.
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
    Why = 'not with FULLpcg'
  else if (Input%SchurDisk) then
    Why = 'not with SCHDisk'
  else if ((HZERO == 'DYALL') .or. (.not. do_FIC)) then
    ! PC-/SC-NEVPT2 never runs the Schur solver (MAXIter is set to 0 with the Dyall H0, see PROCINP_CASPT2)
    Why = 'not with PC-/SC-NEVPT2 (no Schur solver: MAXIter is 0 with the Dyall H0)'
  end if
  Chunks = .false.
  if (Why == '') then
    NH = Case_Size(iCaseH1,iCaseH2)
    ! Share of one process (the blocks are global arrays distributed by columns); all processes take the same
    ! decision
    NPr = 1
#   ifdef _MOLCAS_MPP_
    if (Is_Real_Par()) NPr = nProcs
#   endif
    NHr = (NH+NPr-1)/NPr
    ! Memory for case H per process: 1/DirectH_MemFactor of the available memory, at most HDMAx; the smallest over the
    ! processes
    call mma_maxDBLE(MaxMem)
    HMem(1) = real(MaxMem,kind=wp)/real(DirectH_MemFactor,kind=wp)
    if (Input%SchurHMaxMB > 0) HMem(1) = min(HMem(1),real(Input%SchurHMaxMB,kind=wp)*Reals_per_MB)
#   ifdef _MOLCAS_MPP_
    if (Is_Real_Par()) call GADGOP(HMem,1,'min')
#   endif
    if (real(NCopy*NHr,kind=wp) <= HMem(1)) then
      ! Whole blocks
      call Sgm_HCore_Alloc(.false.,Par=.true.)
      if (.not. HInCore) Why = 'not enough memory for the in-core case-H scratch'
    else if (Input%SchurHChunks .and. Grad_Chunkable(NPr)) then
      ! Gradient in chunks (both passes of a multi-state gradient): NArrGrad arrays of the size of a batch, besides the
      ! accumulators of SIGDER
      call Chunk_Plan((HMem(1)-real(Sigder_Acc_Size(),kind=wp))/real(NArrGrad,kind=wp),NPr,Chunks)
      if (.not. Chunks) Why = 'not enough memory for one column of case H and the gradient accumulators'
    else if (GradRun .or. Keep) then
      write(Why,'(a,i0,a)') 'not enough memory for ',NCopy,' copies of case H'
      if (Grad_Chunkable(NPr)) then
        Why = trim(Why)//' (HDCHunks keeps case H in chunks, slower)'
      else if (Input%SchurHChunks) then
        Why = trim(Why)//' (HDCHunks: not with MAXIter 0, PROP, parallel runs or without RI/CD)'
      end if
    else if (.not. RHS_Chunkable()) then
      write(Why,'(a,i0,a)') 'not enough memory for ',NCopy,' copies of case H (chunks need RI/CD integrals with RHSALL2)'
    else
      ! Chunks: three arrays of the size of a batch at the end of the solve (b_H in lgBH, x_H in the scratch, and the
      ! temporary of Block_Dot for the denominator products), so that HDMAx is not exceeded
      call Chunk_Plan(HMem(1)/Three,NPr,Chunks)
      if (.not. Chunks) Why = 'not enough memory for one column of case H'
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
  if (.not. Chunks) then
    do iCase=iCaseH1,iCaseH2
      do iSym=1,nSym
        if (Sgm_HCore_Block(iSym,iCase) == 0) cycle
        call RHS_ALLO(nASup(iSym,iCase),nISup(iSym,iCase),lgBH(iSym,iCase))
      end do
    end do
    call Sgm_HCore_Zero()
  end if
  call SetRange(1,iCaseRL)
  DirectH = .true.
  DirectH_Chunks = Chunks
  DirectH_Grad = do_grad
  DirectH_Keep = Keep
  if (Chunks .and. do_grad) then
    ! OLagNS_RI holds no whole case-H block (OLagNS_RI_HPass), so its largest amplitude array (MEMORY_ESTIMATE) is
    ! one of cases 1-11 (as set in SIZES otherwise)
    nAmp_OLagNS = maxval(nASup(1:nSym,1:iCaseRL)*nISup(1:nSym,1:iCaseRL))
    if (do_csf) nAmp_OLagNS = max(nAmp_OLagNS,2*maxval(nASup(1:nSym,[1,4,5])*nISup(1:nSym,[1,4,5])))
  end if
  LamHFact = One
  LamHScaled = .false.
  HOnDisk = .false.
  nHTotal0 = nHTotal
  if (iPrGlb >= USUAL) then
    if (Chunks) then
      write(u6,'(1x,a,i0,a,i0,a,f10.3,a)') 'HDIRect: case H is kept in memory only, in ',nChunk,' chunks (',nBatch, &
                                           ' batches) of together',real(NH,kind=wp)*GB_per_Real,' GB'
      if (iPrGlb >= VERBOSE) then
        write(u6,'(1x,a)') '  Chunk  Symmetry  Case  Columns          Batch'
        do iC=1,nChunk
          write(u6,'(1x,i7,i10,i6,i8,a,i8,i7)') iC,Chunk(1,iC),Chunk(2,iC),Chunk(3,iC),' -',Chunk(4,iC),Chunk(5,iC)
        end do
      end if
    else
      write(u6,'(1x,a,i0,a,f10.3,a)') 'HDIRect: case H is kept in memory only, ',NCopy,' x',real(NH,kind=wp)*GB_per_Real,' GB'
    end if
  end if

end subroutine Schur_DirectH_Begin

subroutine Schur_DirectH_End(Defer_Report)

  ! End of direct case H for a state (EQCTL2; with DirectH_Keep DENS after the last reader of case H, or CASPT2
  ! after PRPCTL): with DirectH free the in-core copies of case H and give the vector utilities all cases again
  ! (b_H.x_H per block for the multi-state couplings, Schur_H_Coup_Dot, stays; it was kept at the end of the
  ! amplitude equation). Otherwise only check that the utilities handle all cases (a range left restricted would
  ! silently drop case H in later steps).
  ! Defer_Report (DENS): leave the CASPT2_HDIRECT report to the next call, so that it stays after the property
  ! labels and counts any case-H disk access up to there.

  logical(kind=iwp), optional, intent(in) :: Defer_Report
  real(kind=wp) :: HCount(1)
  logical(kind=iwp) :: Defer
  character(len=80) :: Line

  Defer = .false.
  if (present(Defer_Report)) Defer = Defer_Report
  if (DirectH) then
    HReport = .true.
    if ((iPrGlb >= DEBUG) .and. (.not. DirectH_Grad)) call Print_H_Dots()
    ! (HDotBX was formed at the end of the amplitude equation, Direct_Solution or Chunk_Solution)
    call Free_H(lgBH)
    call Free_H(lgXH)
    call Free_H(lgXC)
    call Sgm_HCore_Free()
    call SetRange(1,MxCase)
    HSrc(:) = HSrc_None
    ! The case-H entries of the denominator report, if H0SPCT did not print them
    call H0Spct_Keep_Free()
    call mma_deallocate(Chunk,safe='*')
    nChunk = 0
    nBatch = 0
    DirectH_Chunks = .false.
    DirectH = .false.
    DirectH_Grad = .false.
    DirectH_Keep = .false.
    MSComb = .false.
  else if ((iVecCaseLo /= 1) .or. (iVecCaseHi /= MxCase)) then
    write(Line,'(a,i0,a,i0)') 'vector utilities still restricted to cases ',iVecCaseLo,'-',iVecCaseHi
    call SysAbendMsg('Schur_DirectH_End',trim(Line),' ')
  end if
  if (HReport .and. (.not. Defer)) then
    ! For the tests: the direct path was taken, and case H was neither read nor written on disk (summed over the
    ! processes, so that any process touching case H on disk shows)
    HCount(1) = real(nHTotal-nHTotal0,kind=wp)
#   ifdef _MOLCAS_MPP_
    if (Is_Real_Par()) call GADGOP(HCount,1,'+')
#   endif
    call Add_Info('CASPT2_HDIRECT',[One,HCount(1)],2,1)
    HReport = .false.
  end if

end subroutine Schur_DirectH_End

subroutine Schur_H_Dots(What,V)
  ! With DirectH, after Schur_Finish: add the case-H dot products, from memory, to an array of block overlaps
  ! as returned by POVLVEC (blocks, sums over symmetry, over cases and the total), as formed at the end of the
  ! amplitude equation (HDotKeep: Direct_Solution, or batch by batch Chunk_Solution).
  ! What  in     HDot_BX: b_H.x_H (RHS.X, energy); HDot_XX: x_H.x_H (norm); HDot_XDX: x_H.D_H x_H, D_H the
  !              diagonal of H0-E0 with the shifts of the equations (as PSGMDIA); HDot_XD0X: the same without
  !              the shifts
  ! V     inout  array of block overlaps, V(iSym,iCase)

  integer(kind=iwp), intent(in) :: What
  real(kind=wp), intent(inout) :: V(0:8,0:MxCase)
  integer(kind=iwp) :: iCase, iSym
  real(kind=wp) :: Dot

  do iCase=iCaseH1,iCaseH2
    do iSym=1,nSym
      if (nInDep(iSym,iCase)*nASup(iSym,iCase)*nISup(iSym,iCase) == 0) cycle
      Dot = HDotKeep(iSym,iCase,What)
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
  ! Keep b_H.x_H per block (HDotBX) for Schur_H_Coup_Dot, with b_H in lgBH and x_H in the in-core scratch (second pass
  ! of a multi-state gradient, Schur_XH_Regen); the order of the products is that of HCOUP_BLK and DerHEffX_BLK.

  integer(kind=iwp) :: iCase, iSym, lg_X
  real(kind=wp), external :: RHS_DDot

  HDotBX(:,:) = Zero
  do iCase=iCaseH1,iCaseH2
    do iSym=1,nSym
      lg_X = Sgm_HCore_Block(iSym,iCase)
      if (lg_X /= 0) HDotBX(iSym,iCase) = RHS_DDot(nASup(iSym,iCase),nISup(iSym,iCase),lg_X,Held(lgBH,iSym,iCase))
    end do
  end do
  HDotBX_Set = .true.

end subroutine Keep_HDotBX

subroutine Schur_XH_Regen()
  ! With DirectH_Grad in the second pass of a multi-state gradient (EQCTL2, after the RHS; there is no
  ! amplitude equation): the first pass did not save x_H, so regenerate it from x_R (iVecX, read back from
  ! LUGRAD) as the back substitution of Schur_Finish does, x_H = -D_H^-1 (b_H + H_HR x_R), with b_H from RHSALL2
  ! in the in-core scratch. Keeps b_H in lgBH for b_H.x_H (DerHeffX), then x_H in the same copy (Move_H, lgXH), and
  ! registers x_H as case H of iVecX, iVecC and iVecC2. With MAXIter 0, x_H = -D_H^-1 b_H as in Schur_Diag.

  if (.not. DirectH_Grad) call SysAbendMsg('Schur_XH_Regen','only with direct case H for gradients',' ')
  ! In chunks nothing is held: the readers form x_H of a batch again (Schur_H_Get), and b_H.x_H for DerHeffX is kept
  ! when the right-hand side of the lambda equation forms x_H again (Lambda_RHS_Chunks)
  if (DirectH_Chunks) return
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
  call Move_H()
  call Schur_H_Src(iVecX,HSrc_X)
  call Schur_H_Src(iVecC,HSrc_X)
  call Schur_H_Src(iVecC2,HSrc_X)
  call IO_Stamp('Schur regeneration of x_H')

end subroutine Schur_XH_Regen

subroutine Schur_H_Scale(Fact)
  ! With DirectH_Grad, before the lambda equation (CASPT2_Res, multi-state): scale the case-H part of its
  ! right-hand side, in the in-core scratch, as PSCAVEC(Fact,iVecL,iVecL) does for the rest; Lambda_GH applies the
  ! same factor when it forms the right-hand side again (once per lambda equation).
  ! Fact  in  factor

  real(kind=wp), intent(in) :: Fact

  if (.not. DirectH_Grad) return
  if (LamHScaled) call SysAbendMsg('Schur_H_Scale','the case-H right-hand side of the lambda equation is already', &
                                   'scaled')
  ! (with DirectH_Chunks the scratch holds nothing here; Chunk_RHS and Schur_H_Get apply the factor per batch)
  call HCore_Lin(Fact,Zero)
  LamHFact = Fact
  LamHScaled = .true.

end subroutine Schur_H_Scale

subroutine HCore_Lin(Alpha,Beta)
  ! The blocks (with DirectH_Chunks: the chunks) of case H in the in-core scratch := Alpha times themselves (RHS_SCAL,
  ! skipped for Alpha = 1) + Beta times b_H in lgBH (RHS_DAXPY, skipped for Beta = 0).
  ! Alpha, Beta  in  factors

  real(kind=wp), intent(in) :: Alpha, Beta
  integer(kind=iwp) :: iCase, iSym, jHi, jLo, lg

  do iCase=iCaseH1,iCaseH2
    do iSym=1,nSym
      lg = Sgm_HCore_Block(iSym,iCase)
      if (lg == 0) cycle
      call Blk_Range(iSym,iCase,jLo,jHi)
      if (Alpha /= One) call RHS_SCAL(nASup(iSym,iCase),jHi-jLo+1,lg,Alpha)
      if (Beta /= Zero) call RHS_DAXPY(nASup(iSym,iCase),jHi-jLo+1,Beta,Held(lgBH,iSym,iCase),lg)
    end do
  end do

end subroutine HCore_Lin

subroutine Schur_H_MS_Lambda(Alpha,Beta)
  ! With DirectH_Grad, after the lambda equation (DENS, multi-state): the case-H part of
  ! PLCVEC(Alpha,Beta,iVecX,iVecR), in memory: scratch := Beta lambda_H + Alpha x_H, in the order of PLCVEC
  ! (RHS_SCAL, then RHS_DAXPY). The scratch then stands for case H of iVecR and of iVecC2 (made from iVecR). With
  ! DirectH_Chunks nothing is held: only Alpha, Beta are recorded (MSComb), and Schur_H_Get forms the combination per
  ! batch.
  ! Alpha, Beta  in  factors of x_H and lambda_H

  real(kind=wp), intent(in) :: Alpha, Beta
  integer(kind=iwp) :: iCase, iSym, lg, nAS, nIS

  if (.not. DirectH_Grad) return
  if ((Beta == One) .and. (Alpha == Zero)) return
  if (DirectH_Chunks) then
    ! Nothing is held: the readers after this (OLagNS_RI_HPass) form the combination per batch (Schur_H_Get)
    MSComb = .true.
    MSCombA = Alpha
    MSCombB = Beta
    return
  end if
  do iCase=iCaseH1,iCaseH2
    do iSym=1,nSym
      lg = Sgm_HCore_Block(iSym,iCase)
      if (lg == 0) cycle
      nAS = nASup(iSym,iCase)
      nIS = nISup(iSym,iCase)
      if (Beta == Zero) then
        call Copy_Block(iSym,iCase,Held(lgXH,iSym,iCase),lg)
        call RHS_SCAL(nAS,nIS,lg,Alpha)
      else
        call RHS_SCAL(nAS,nIS,lg,Beta)
        if (Alpha /= Zero) call RHS_DAXPY(nAS,nIS,Alpha,Held(lgXH,iSym,iCase),lg)
      end if
    end do
  end do
  call Schur_H_Src(iVecR,HSrc_Lambda)
  call Schur_H_Src(iVecC2,HSrc_Lambda)

end subroutine Schur_H_MS_Lambda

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

  integer(kind=iwp), intent(in) :: IVECX_, IRHS_, IVECL
  real(kind=wp) :: SavImag, SavReal, SavSigP

  if (DirectH_Chunks) then
    call Lambda_RHS_Chunks(IVECX_,IRHS_,IVECL)
    return
  end if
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
  call GH_Blocks()
  LamHFact = One
  LamHScaled = .false.

end subroutine Schur_Lambda_RHS

subroutine Lambda_RHS_Chunks(IVECX_,IRHS_,IVECL)
  ! Schur_Lambda_RHS with DirectH_Chunks (gradients): the operations of Sgm_Sigma(Two,Two,IVECX_,IVECL,
  ! IVECH) with the diagonal without shifts, and the case-H sources x_H formed again batch by batch, as the back
  ! substitution (Chunk_Solution) formed them, inside the same transformation to the standard representation. The
  ! H -> R contributions are added after the R -> R ones (whole blocks: in the same lower pass), so the sums differ
  ! from whole blocks in the order of the terms only. The case-H right-hand side g_H is not formed here, but per
  ! batch by Chunk_RHS (Form_GH). Remembers IVECX_ (iVecTSR) for Form_GH.
  ! IVECX_  in  vector with the amplitudes (SR basis); unchanged on exit
  ! IRHS_   in  vector with b_R
  ! IVECL   in  vector receiving the right-hand side (R part)

  integer(kind=iwp), intent(in) :: IVECX_, IRHS_, IVECL
  real(kind=wp) :: CPU, CPU0, CPU1, SavImag, SavReal, SavSigP, TIO, TIO0, TIO1
  real(kind=wp), allocatable :: VecKeep(:)

  iVecTSR = IVECX_
  call SetRange(1,iCaseRL)
  call PSCAVEC(One,IRHS_,IVECL)
  call Sgm_Init()
  ! The diagonal without the shifts
  SavReal = real_shift
  SavImag = imag_shift
  SavSigP = sigma_p_epsilon
  real_shift = Zero
  imag_shift = Zero
  sigma_p_epsilon = Zero
  call PSGMDIA(Two,Two,IVECX_,IVECL)
  real_shift = SavReal
  imag_shift = SavImag
  sigma_p_epsilon = SavSigP
  call BackupVecs(1,IVECX_,VecKeep)
  call PTRTOC(0,IVECX_,IVECX_)
  call PTRTOC(1,IVECL,IVECL)
  call Sgm_Fock_Setup()
  call TIMING(CPU0,CPU,TIO0,TIO)
  ! R -> R (the in-core scratch holds no batch, so the case-H sources are skipped)
  call Sgm_HCore_Free()
  call Sgm_Lower(Two,IVECX_,IVECL,1,nCases,iVecHCore)
  call Sgm_Upper(Two,IVECX_,IVECL,1,iCaseH1-1,IVECL)
  ! H -> R, batch by batch: x_H = -D_H^-1 (b_H + H_HR x_R) (with the shifts, as in the amplitude equation); for the
  ! multi-state derivative of the effective Hamiltonian (DerHeffX, second pass) also b_H.x_H per block (HDotBX)
  call H_Batches(IVECX_,IVECL,Two,.true.,KeepBX=IFMSCOUP)
  call TIMING(CPU1,CPU,TIO1,TIO)
  call Sgm_Fock_Free()
  call PTRTOSR(1,IVECX_,IVECX_)
  call BackupVecs(2,IVECX_,VecKeep)
  call PTRTOSR(0,IVECL,IVECL)
  CPUSGM = CPUSGM+(CPU1-CPU0)
  TIOSGM = TIOSGM+(TIO1-TIO0)
  LamHFact = One
  LamHScaled = .false.

end subroutine Lambda_RHS_Chunks

subroutine Lambda_GH()
  ! With DirectH_Grad, for the back substitution of the lambda equation: the in-core scratch := its case-H right-hand
  ! side again, g_H = 2 (D0_H - D_H) x_H from lgXH (as Schur_Lambda_RHS), times the factor of Schur_H_Scale if it
  ! was applied (the same operations in the same order, so g_H is the one of the setup).

  call Copy_H(lgXH,.false.)
  call GH_Blocks()
  if (LamHScaled) call HCore_Lin(LamHFact,Zero)

end subroutine Lambda_GH

subroutine GH_Blocks()
  ! The in-core scratch := 2 (D0_H - D_H) x_H, block by block, with x_H in the scratch (D_H with, D0_H without the
  ! shifts); one temporary of the size of a block.

  integer(kind=iwp) :: iCase, iSym, jHi, jLo, lg_D, lg_T, nAS, nIS

  do iCase=iCaseH1,iCaseH2
    do iSym=1,nSym
      lg_T = Sgm_HCore_Block(iSym,iCase)
      if (lg_T == 0) cycle
      nAS = nASup(iSym,iCase)
      ! The columns held (all of the block, or those of a chunk)
      call Blk_Range(iSym,iCase,jLo,jHi)
      nIS = jHi-jLo+1
      call RHS_ALLO(nAS,nIS,lg_D)
      call Copy_Block(iSym,iCase,lg_T,lg_D)
      call H_Diag(iSym,iCase,lg_T,.false.)
      call H_Diag(iSym,iCase,lg_D,.true.)
      call RHS_DAXPY(nAS,nIS,-One,lg_D,lg_T)
      call RHS_SCAL(nAS,nIS,lg_T,Two)
      call RHS_FREE(lg_D)
    end do
  end do

end subroutine GH_Blocks

subroutine H_Diag(iSym,iCase,lg,Shifted)
  ! Multiply the case-H block (iSym,iCase) in memory by the diagonal of H0-E0, as PSGMDIA. The array holds the
  ! columns of the block that the in-core scratch holds (Blk_Range: a chunk with DirectH_Chunks).
  ! iSym, iCase  in  block
  ! lg           in  handle (RHS_ALLO) of the array
  ! Shifted      in  with the current real, imaginary and sigma-p shifts (D_H); otherwise without (D0_H)

  integer(kind=iwp), intent(in) :: iSym, iCase, lg
  logical(kind=iwp), intent(in) :: Shifted
  integer(kind=iwp) :: JD, jHi, jLo, nAS, nIS
  real(kind=wp) :: SavImag, SavReal, SavSigP
  real(kind=wp), allocatable :: BD(:), ID(:)

  nAS = nASup(iSym,iCase)
  nIS = nISup(iSym,iCase)
  call mma_allocate(BD,nAS,Label='BD')
  call mma_allocate(ID,nIS,Label='ID')
  JD = IDBMAT(iSym,iCase)
  call DDAFILE(LUSBT,2,BD,nAS,JD)
  call DDAFILE(LUSBT,2,ID,nIS,JD)
  call Blk_Range(iSym,iCase,jLo,jHi)
  if (Shifted) then
    call RHS_SGMDIA(nAS,jHi-jLo+1,lg,BD,ID(jLo:jHi))
  else
    SavReal = real_shift
    SavImag = imag_shift
    SavSigP = sigma_p_epsilon
    real_shift = Zero
    imag_shift = Zero
    sigma_p_epsilon = Zero
    call RHS_SGMDIA(nAS,jHi-jLo+1,lg,BD,ID(jLo:jHi))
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
  ! columns as MKWWOPH does, on all processes (one-sided gets of one section at a time, then a synchronization),
  ! for Schur_H_WW_Dot. Each process holds two sections (at most MODVEC columns each), not two whole blocks.
  ! iVec, jVec  in  vector numbers on LURHS

  use BLAS_wrappers, only: ddot_

  integer(kind=iwp), intent(in) :: iVec, jVec
  integer(kind=iwp) :: iCase, IIEND, IISTA, iSym, lg_V1, lg_V2, MDVEC, nAS, nIS, NSCT
  real(kind=wp), allocatable :: W1(:), W2(:)

  HDotWW(:,:) = Zero
  do iCase=iCaseH1,iCaseH2
    do iSym=1,nSym
      nAS = nASup(iSym,iCase)
      nIS = nISup(iSym,iCase)
      if (NINDEP(iSym,iCase)*nAS*nIS == 0) cycle
      MDVEC = MODVEC(iSym,iCase)
      call mma_allocate(W1,nAS*MDVEC,Label='W1')
      call mma_allocate(W2,nAS*MDVEC,Label='W2')
      lg_V1 = Schur_H_Handle(iSym,iCase,iVec)
      lg_V2 = Schur_H_Handle(iSym,iCase,jVec)
      do IISTA=1,nIS,MDVEC
        IIEND = min(IISTA-1+MDVEC,nIS)
        NSCT = nAS*(1+IIEND-IISTA)
        W1(:) = Zero
        W2(:) = Zero
        if (lg_V1 /= 0) call Get_Cols(lg_V1,nAS,IISTA,IIEND,W1)
        if (lg_V2 /= 0) call Get_Cols(lg_V2,nAS,IISTA,IIEND,W2)
        HDotWW(iSym,iCase) = HDotWW(iSym,iCase)+DDot_(NSCT,W1,1,W2,1)
      end do
      call GASync()
      call mma_deallocate(W1)
      call mma_deallocate(W2)
    end do
  end do
  HDotWW_Set = .true.

end subroutine Schur_H_WW_Prepare

subroutine Get_Cols(lg,nAS,jLo,jHi,W)
  ! Copy columns jLo..jHi of the RHS array lg (nAS rows; a global array in parallel runs, one-sided get) to W.
  ! lg        in   handle (RHS_ALLO)
  ! nAS       in   number of rows
  ! jLo, jHi  in   first and last column
  ! W         out  the columns, nAS x (jHi-jLo+1)

  use fake_GA, only: GA_Arrays

  integer(kind=iwp), intent(in) :: lg, nAS, jLo, jHi
  real(kind=wp), intent(out) :: W(nAS*(jHi-jLo+1))

# ifdef _MOLCAS_MPP_
  if (Is_Real_Par()) then
    call GA_Get(lg,1,nAS,jLo,jHi,W,nAS)
    return
  end if
# endif
  W(:) = GA_Arrays(lg)%A(nAS*(jLo-1)+1:nAS*jHi)

end subroutine Get_Cols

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

  ! With chunks the readers form T + lambda/2 of case H again (Schur_H_Get)
  if ((.not. DirectH_Grad) .or. DirectH_Chunks) return
  do iCase=iCaseH1,iCaseH2
    do iSym=1,nSym
      if (Sgm_HCore_Block(iSym,iCase) == 0) cycle
      call RHS_DAXPY(nASup(iSym,iCase),nISup(iSym,iCase),Scal,Sgm_HCore_Block(iSym,iCase),Held(lgXH,iSym,iCase))
    end do
  end do

end subroutine Schur_H_Add_Lambda

subroutine Schur_H_Src(iVec,iSrc)
  ! Register the case-H source in memory of vector iVec for Schur_H_Read.
  ! iVec  in  vector number on LURHS
  ! iSrc  in  HSrc_None, HSrc_X, HSrc_Lambda or HSrc_Zero

  integer(kind=iwp), intent(in) :: iVec, iSrc

  if ((iVec < 1) .or. (iVec > MxVec)) call SysAbendMsg('Schur_H_Src','vector number out of range',' ')
  ! With chunks no vector has a case-H source in memory: every reader of case H forms it again (Schur_H_Get), and a
  ! read of case H that is missed aborts (RHS_READ)
  if ((.not. DirectH) .or. DirectH_Chunks) return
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
      if (Sgm_HCore_Block(iSym,iCase) == 0) cycle
      if (ToC) then
        call Copy_Block(iSym,iCase,Sgm_HCore_Block(iSym,iCase),Held(lgC,iSym,iCase))
      else
        call Copy_Block(iSym,iCase,Held(lgC,iSym,iCase),Sgm_HCore_Block(iSym,iCase))
      end if
    end do
  end do

end subroutine Copy_H

subroutine Move_H()
  ! At the end of the amplitude equation with DirectH_Keep: copy x_H from the in-core scratch into the copy of b_H
  ! (lgBH), whose handles then become those of x_H (lgXH := lgBH, lgBH := 0). Aborts if x_H is already held.

  if (any(lgXH(:,:) /= 0)) call SysAbendMsg('Move_H','x_H is already held in memory',' ')
  call Copy_H(lgBH,.true.)
  lgXH(:,:) = lgBH(:,:)
  lgBH(:,:) = 0

end subroutine Move_H

function Held(lgC,iSym,iCase) result(lg)
  ! The handle of block (iSym,iCase) of an in-core copy of case H (lgBH or lgXH), for a block that the in-core
  ! scratch holds; abort if the copy does not hold it (not allocated, or moved by Move_H).
  ! lgC          in  handles of the copy
  ! iSym, iCase  in  block

  integer(kind=iwp) :: lg
  integer(kind=iwp), intent(in) :: lgC(8,iCaseH1:iCaseH2), iSym, iCase
  character(len=80) :: Line

  lg = lgC(iSym,iCase)
  if (lg == 0) then
    write(Line,'(a,i0,a,i0)') 'case ',iCase,', symmetry ',iSym
    call SysAbendMsg('Held','in-core copy of case H not held for block',trim(Line))
  end if

end function Held

subroutine Copy_Block(iSym,iCase,lg_S,lg_T)
  ! Copy the case-H block (iSym,iCase) (nASup x nISup; with DirectH_Chunks the chunk of it in the in-core scratch,
  ! Blk_Range) from the RHS array lg_S to the RHS array lg_T.
  ! iSym, iCase  in  block
  ! lg_S, lg_T   in  handles (RHS_ALLO) of the source and the target

  integer(kind=iwp), intent(in) :: iSym, iCase, lg_S, lg_T
  integer(kind=iwp) :: jHi, jLo

  call Blk_Range(iSym,iCase,jLo,jHi)
  call RHS_SCAL(nASup(iSym,iCase),jHi-jLo+1,lg_T,Zero)
  call RHS_DAXPY(nASup(iSym,iCase),jHi-jLo+1,One,lg_S,lg_T)

end subroutine Copy_Block

subroutine Chunk_Plan(Budget,NPr,Fits)
  ! Split case H into chunks for DirectH_Chunks (see the header): the non-empty blocks in case and symmetry order,
  ! each cut into column ranges, grouped into batches in which the chunks take at most Budget reals per process.
  ! A block is split only where a batch is full, so a batch holds at most one chunk of a block, and the chunks of a
  ! block come in increasing column order. The plan depends only on Budget (the same on all processes) and the
  ! sizes, so all processes make the same one.
  ! Budget  in   memory for one array of the size of a batch, reals per process
  ! NPr     in   number of processes (the columns of a chunk are distributed over them)
  ! Fits    out  .false. if not even one column fits (then no plan is made)

  real(kind=wp), intent(in) :: Budget
  integer(kind=iwp), intent(in) :: NPr
  logical(kind=iwp), intent(out) :: Fits
  integer(kind=iwp) :: iCase, iSym, j, Load, nAS, nCol, nFit, nIS, nTot

  Fits = .false.
  nTot = 0
  do iCase=iCaseH1,iCaseH2
    nTot = nTot+sum(nISup(1:nSym,iCase))
  end do
  call mma_deallocate(Chunk,safe='*')
  call mma_allocate(Chunk,5,max(1,nTot),Label='Chunk')
  nChunk = 0
  nBatch = 1
  Load = 0
  do iCase=iCaseH1,iCaseH2
    do iSym=1,nSym
      nAS = nASup(iSym,iCase)
      nIS = nISup(iSym,iCase)
      if (nInDep(iSym,iCase)*nAS*nIS == 0) cycle
      j = 1
      do while (j <= nIS)
        ! Columns that still fit in this batch (each process holds up to ceiling(n/NPr) of n columns)
        nFit = int((Budget-real(Load,kind=wp))/real(nAS,kind=wp),kind=iwp)*NPr
        if (nFit < 1) then
          if (Load == 0) then
            call mma_deallocate(Chunk)
            nChunk = 0
            nBatch = 0
            return
          end if
          nBatch = nBatch+1
          Load = 0
          cycle
        end if
        nCol = min(nIS-j+1,nFit)
        nChunk = nChunk+1
        Chunk(:,nChunk) = [iSym,iCase,j,j+nCol-1,nBatch]
        Load = Load+((nCol+NPr-1)/NPr)*nAS
        j = j+nCol
      end do
    end do
  end do
  Fits = .true.

end subroutine Chunk_Plan

function RHS_Chunkable()
  ! Whether the RHS builder of EQCTL2 can form case H chunk by chunk (RHSALL2 with ADDRHSH: RI/CD integrals, the
  ! RHSALL2 algorithm, not RHSDirect, not the striped builder).

  use ChoCASPT2, only: iALGO
# ifdef _MOLCAS_MPP_
  use caspt2_global, only: iParRHS
# endif

  logical(kind=iwp) :: RHS_Chunkable

  RHS_Chunkable = IfChol .and. (iALGO == 1) .and. (.not. RHSDIRECT)
# ifdef _MOLCAS_MPP_
  RHS_Chunkable = RHS_Chunkable .and. (iParRHS /= 4)
# endif

end function RHS_Chunkable

subroutine Load_Batch(iB,WithB)
  ! With DirectH_Chunks: make the in-core scratch hold the chunks of batch iB (not initialized), and with WithB an
  ! in-core copy lgBH of the same shape for b_H.
  ! iB     in  batch
  ! WithB  in  also allocate lgBH

  integer(kind=iwp), intent(in) :: iB
  logical(kind=iwp), intent(in) :: WithB
  integer(kind=iwp) :: iC, iCase, iSym, jHi, jLo

  call Sgm_HCore_Free()
  call Free_H(lgBH)
  do iC=1,nChunk
    if (Chunk(5,iC) /= iB) cycle
    iSym = Chunk(1,iC)
    iCase = Chunk(2,iC)
    jLo = Chunk(3,iC)
    jHi = Chunk(4,iC)
    call Sgm_HCore_Alloc_Chunk(iSym,iCase,jLo,jHi)
    if (WithB) call RHS_ALLO(nASup(iSym,iCase),jHi-jLo+1,lgBH(iSym,iCase))
  end do

end subroutine Load_Batch

subroutine Form_BH()
  ! With DirectH_Chunks: the in-core scratch := b_H of the chunks it holds (RHSALL2 for case H only; ADDRHSH forms
  ! the columns of the chunks).

  call Sgm_HCore_Zero()
  call RHSALL2(0,iVecHCore)

end subroutine Form_BH

subroutine Chunk_RHS(IVEC,Lambda)
  ! With DirectH_Chunks: IVEC_R := IVEC_R - H_RH Y_H, Y_H = -D_H^-1 b_H (the reduced right-hand side, as Schur_RHS),
  ! batch by batch with b_H formed in the in-core scratch. For the lambda equation (gradients in chunks) b_H is its
  ! case-H right-hand side g_H = 2 (D0_H - D_H) x_H, formed per batch from x_H = -D_H^-1 (b_H + H_HR x_R) formed again
  ! from the amplitudes (iVecTSR) as the back substitution (Chunk_Solution) formed it, and g_H as GH_Blocks forms it.
  ! IVEC    in  vector (SR basis)
  ! Lambda  in  the lambda equation

  integer(kind=iwp), intent(in) :: IVEC
  logical(kind=iwp), intent(in) :: Lambda
  integer(kind=iwp) :: iB
  real(kind=wp) :: CPU, CPU0, CPU1, TIO, TIO0, TIO1
  real(kind=wp), allocatable :: VecKeep(:)

  call Sgm_Init()
  call PTRTOC(1,IVEC,IVEC)
  if (Lambda) then
    call BackupVecs(1,iVecTSR,VecKeep)
    call PTRTOC(0,iVecTSR,iVecTSR)
  end if
  call Sgm_Fock_Setup()
  call TIMING(CPU0,CPU,TIO0,TIO)
  do iB=1,nBatch
    call Load_Batch(iB,.false.)
    call Form_BH()
    if (Lambda) then
      call Sgm_Upper(One,iVecTSR,iVecHCore,iCaseH1,iCaseH2,iVecHCore)
      call Sgm_HCore_Resdia(-One)
      call GH_Blocks()
      ! The factor of Schur_H_Scale (multi-state: VECROT of the state), as Lambda_GH applies it with whole blocks
      if (LamHScaled) call HCore_Lin(LamHFact,Zero)
    end if
    call Sgm_HCore_Resdia(-One)
    call Sgm_Lower(-One,IVEC,IVEC,iCaseH1,iCaseH2,iVecHCore)
  end do
  call Sgm_HCore_Free()
  call TIMING(CPU1,CPU,TIO1,TIO)
  call Sgm_Fock_Free()
  if (Lambda) then
    call PTRTOSR(1,iVecTSR,iVecTSR)
    call BackupVecs(2,iVecTSR,VecKeep)
  end if
  call PTRTOSR(0,IVEC,IVEC)
  CPUSGM = CPUSGM+(CPU1-CPU0)
  TIOSGM = TIOSGM+(TIO1-TIO0)

end subroutine Chunk_RHS

subroutine Chunk_Solution(Coupling)
  ! With DirectH_Chunks, at the end of the solve (energies only): batch by batch, b_H in lgBH, x_H = -D_H^-1 (b_H +
  ! H_HR x_R) (without Coupling: x_H = -D_H^-1 b_H, MAXIter 0) in the in-core scratch, then the dot products for
  ! Schur_H_Dots (HDotKeep), b_H.x_H for the multi-state couplings (HDotBX) and the case-H entries of the
  ! denominator report. Nothing of case H is kept afterwards.
  ! Coupling  in  with the coupling term H_HR x_R

  logical(kind=iwp), intent(in) :: Coupling
  integer(kind=iwp) :: iB
  real(kind=wp) :: CPU, CPU0, CPU1, TIO, TIO0, TIO1
  real(kind=wp), allocatable :: VecKeep(:)

  HDotKeep(:,:,:) = Zero
  HDotBX(:,:) = Zero
  call H0Spct_Keep_Begin()
  if (Coupling) then
    call Sgm_Init()
    call BackupVecs(1,iVecX,VecKeep)
    call PTRTOC(0,iVecX,iVecX)
    call Sgm_Fock_Setup()
  end if
  call TIMING(CPU0,CPU,TIO0,TIO)
  do iB=1,nBatch
    call Load_Batch(iB,.true.)
    call Form_BH()
    call Copy_H(lgBH,.true.)
    if (Coupling) call Sgm_Upper(One,iVecX,iVecHCore,iCaseH1,iCaseH2,iVecHCore)
    call Sgm_HCore_Resdia(-One)
    call Keep_Dots()
    call Keep_Spct()
  end do
  call Sgm_HCore_Free()
  call Free_H(lgBH)
  call TIMING(CPU1,CPU,TIO1,TIO)
  if (Coupling) then
    call Sgm_Fock_Free()
    call PTRTOSR(1,iVecX,iVecX)
    call BackupVecs(2,iVecX,VecKeep)
    CPUSGM = CPUSGM+(CPU1-CPU0)
    TIOSGM = TIOSGM+(TIO1-TIO0)
  end if
  HDotBX_Set = .true.

end subroutine Chunk_Solution

subroutine Schur_H_Get_Begin(iVecL,InC)
  ! With DirectH_Chunks and DirectH_Grad, before a series of Schur_H_Get calls: bring lambda (iVecL, SR basis) into the
  ! contravariant standard representation in place, as Schur_HR does for its source, once for the series;
  ! Schur_H_Get_Free brings it back (BackupVecs). iVecL = 0: x_H only.
  ! iVecL  in  vector with lambda, or 0
  ! InC    in  optional: iVecL is already in the contravariant standard representation (made by PTRTOC(0) from the SR
  !            basis, as here; e.g. in TRDNS2O); it is used as it is and left so

  integer(kind=iwp), intent(in) :: iVecL
  logical(kind=iwp), intent(in), optional :: InC

  if (.not. (DirectH_Chunks .and. DirectH_Grad)) call SysAbendMsg('Schur_H_Get_Begin','only for gradients','with case H in chunks')
  if (iVecLC /= 0) call SysAbendMsg('Schur_H_Get_Begin','Schur_H_Get_Free was not called',' ')
  iVecLC = iVecL
  LamInC = .false.
  if (present(InC)) LamInC = InC
  if ((iVecL == 0) .or. LamInC) return
  call Sgm_Init()
  call SetRange(1,iCaseRL)
  call BackupVecs(1,iVecL,LamKeep)
  call PTRTOC(0,iVecL,iVecL)

end subroutine Schur_H_Get_Begin

subroutine Schur_H_Get(iB,iVecTC)
  ! With DirectH_Chunks and DirectH_Grad, after the lambda equation, for the readers of case H in the gradient code
  ! (between Schur_H_Get_Begin and Schur_H_Get_Free): form batch iB of case H again. x_H = -D_H^-1 (b_H + H_HR x_R)
  ! into lgXC (as the back substitution of the amplitude equation, Chunk_Solution), and, if Schur_H_Get_Begin was given
  ! lambda, lambda_H = -D_H^-1 (g_H + H_HR lambda_R), g_H = 2 (D0_H - D_H) x_H, into the in-core scratch (as the back
  ! substitution of the lambda equation with whole blocks, Lambda_GH and Schur_HR; g_H times the factor of
  ! Schur_H_Scale). With MSComb (iVecR holds R' = a x_R + b lambda_R, Schur_H_MS_Lambda) the scratch receives
  ! a x_H + b lambda_H = -D_H^-1 (a b_H + b g_H + H_HR R') instead, with b_H of the batch kept in lgBH. The arrays of the
  ! previous batch are freed. Schur_H_Chunk gives the handles and columns per block. Each call forms the right-hand side b_H of the
  ! batch (RHSALL2 for case H only) and one or two R -> H passes.
  ! iB      in  batch (1..Schur_H_nBatch())
  ! iVecTC  in  vector with the amplitudes T in the contravariant standard representation (iVecC after CASPT2_Res)

  integer(kind=iwp), intent(in) :: iB, iVecTC
  integer(kind=iwp) :: iCase, iSym, lg
  real(kind=wp) :: CPU, CPU0, CPU1, TIO, TIO0, TIO1
  logical(kind=iwp) :: OwnFock

  if (.not. (DirectH_Chunks .and. DirectH_Grad)) call SysAbendMsg('Schur_H_Get','only for gradients','with case H in chunks')
  call Free_H(lgXC)
  ! With MSComb b_H of the batch is kept for the combination (lgBH)
  call Load_Batch(iB,MSComb .and. (iVecLC > 0))
  call Form_BH()
  if (MSComb .and. (iVecLC > 0)) call Copy_H(lgBH,.true.)
  call Sgm_Init()
  call SetRange(1,iCaseRL)
  ! The Fock blocks of the coupling passes: those of the caller if it has set them up (SIGDER, from the same FIFA), else
  ! set up here
  OwnFock = .not. allocated(FIT_Full)
  if (OwnFock) call Sgm_Fock_Setup()
  call TIMING(CPU0,CPU,TIO0,TIO)
  call Sgm_Upper(One,iVecTC,iVecHCore,iCaseH1,iCaseH2,iVecHCore)
  call Sgm_HCore_Resdia(-One)
  do iCase=iCaseH1,iCaseH2
    do iSym=1,nSym
      lg = Sgm_HCore_Block(iSym,iCase)
      if (lg == 0) cycle
      call RHS_ALLO(nASup(iSym,iCase),Chunk_Cols(iSym,iCase),lgXC(iSym,iCase))
    end do
  end do
  call Copy_H(lgXC,.true.)
  if (iVecLC > 0) then
    call GH_Blocks()
    if (LamHScaled) call HCore_Lin(LamHFact,Zero)
    ! With MSComb, iVecLC holds R' = a x_R + b lambda_R: a x_H + b lambda_H = -D_H^-1 (a b_H + b g_H + H_HR R'), since
    ! x_H and lambda_H are formed with the same D_H (with the shifts of the equations); g_H carries the factor of
    ! Schur_H_Scale, as the right-hand side that lambda solved
    if (MSComb) call HCore_Lin(MSCombB,MSCombA)
    call Sgm_Upper(One,iVecLC,iVecHCore,iCaseH1,iCaseH2,iVecHCore)
    call Sgm_HCore_Resdia(-One)
  end if
  call TIMING(CPU1,CPU,TIO1,TIO)
  if (OwnFock) call Sgm_Fock_Free()
  CPUSGM = CPUSGM+(CPU1-CPU0)
  TIOSGM = TIOSGM+(TIO1-TIO0)

end subroutine Schur_H_Get

subroutine H_Batches(IVEC,JVEC,Fact,FormB,KeepBX)
  ! With DirectH_Chunks: the passes through case H, batch by batch (Load_Batch), for IVEC in the contravariant and JVEC
  ! in the covariant standard representation (Fock blocks and lists set up by the caller): the in-core scratch := b_H
  ! of the batch (FormB, Form_BH) or zero, += H_HR IVEC_R, times -D_H^-1 (with the shifts), then JVEC_R += Fact H_RH
  ! times it. Schur_Sigma (S*p, zero) and Lambda_RHS_Chunks (x_H formed again, b_H); the scratch is freed at the end.
  ! IVEC, JVEC  in  vectors
  ! Fact        in  factor of the H -> R pass
  ! FormB       in  start from b_H instead of zero
  ! KeepBX      in  optional, with FormB: keep b_H.x_H per block (HDotBX, with the other dot products of Keep_Dots in
  !                  HDotKeep, which nothing reads after the amplitude equation), b_H in lgBH per batch

  integer(kind=iwp), intent(in) :: IVEC, JVEC
  real(kind=wp), intent(in) :: Fact
  logical(kind=iwp), intent(in) :: FormB
  logical(kind=iwp), intent(in), optional :: KeepBX
  integer(kind=iwp) :: iB
  logical(kind=iwp) :: BX

  BX = .false.
  if (present(KeepBX)) BX = KeepBX .and. FormB
  if (BX) HDotKeep(:,:,:) = Zero
  do iB=1,nBatch
    call Load_Batch(iB,BX)
    if (FormB) then
      call Form_BH()
      if (BX) call Copy_H(lgBH,.true.)
    else
      call Sgm_HCore_Zero()
    end if
    call Sgm_Upper(One,IVEC,JVEC,iCaseH1,iCaseH2,iVecHCore)
    call Sgm_HCore_Resdia(-One)
    if (BX) call Keep_Dots()
    call Sgm_Lower(Fact,IVEC,JVEC,iCaseH1,iCaseH2,iVecHCore)
  end do
  call Sgm_HCore_Free()
  if (BX) then
    call Free_H(lgBH)
    HDotBX_Set = .true.
  end if

end subroutine H_Batches

subroutine Schur_H_Chunk(iSym,iCase,lgX,lgL,jLo,jHi)
  ! The arrays of block (iSym,iCase) of the batch formed by Schur_H_Get: x_H (lgX) and lambda_H (lgL, if formed) for
  ! the columns jLo..jHi of the block (nASup x (jHi-jLo+1)); lgX = 0 (and jLo > jHi) if the batch holds no columns of
  ! the block.
  ! iSym, iCase  in   block
  ! lgX, lgL     out  handles (RHS_ALLO)
  ! jLo, jHi     out  columns

  integer(kind=iwp), intent(in) :: iSym, iCase
  integer(kind=iwp), intent(out) :: lgX, lgL, jLo, jHi

  lgX = lgXC(iSym,iCase)
  lgL = Sgm_HCore_Block(iSym,iCase)
  jLo = 1
  jHi = 0
  if (lgX /= 0) call Sgm_HCore_Cols(iSym,iCase,jLo,jHi)

end subroutine Schur_H_Chunk

subroutine Schur_H_Chunk_Vec(iSym,iCase,Lam,Scal,lgY,jLo,jHi)
  ! A new array (RHS_ALLO, freed by the caller) with the columns jLo..jHi of block (iSym,iCase) that the batch formed by
  ! Schur_H_Get holds (see Schur_H_Chunk): x_H, or with Lam Scal*x_H + lambda_H (the vector of the second loop of the
  ! density and sigma-derivative code, T*Scal + lambda); lgY = 0 (and jLo > jHi) if the batch holds no columns of the block.
  ! iSym, iCase  in   block
  ! Lam, Scal    in   add lambda_H, and the factor of x_H then
  ! lgY          out  handle
  ! jLo, jHi     out  columns

  integer(kind=iwp), intent(in) :: iSym, iCase
  logical(kind=iwp), intent(in) :: Lam
  real(kind=wp), intent(in) :: Scal
  integer(kind=iwp), intent(out) :: lgY, jLo, jHi
  integer(kind=iwp) :: lgL, lgX, nCol

  lgY = 0
  call Schur_H_Chunk(iSym,iCase,lgX,lgL,jLo,jHi)
  if (lgX == 0) return
  nCol = jHi-jLo+1
  call RHS_ALLO(nASup(iSym,iCase),nCol,lgY)
  call RHS_SCAL(nASup(iSym,iCase),nCol,lgY,Zero)
  call RHS_DAXPY(nASup(iSym,iCase),nCol,One,lgX,lgY)
  if (Lam) then
    if (Scal /= One) call RHS_SCAL(nASup(iSym,iCase),nCol,lgY,Scal)
    call RHS_DAXPY(nASup(iSym,iCase),nCol,One,lgL,lgY)
  end if

end subroutine Schur_H_Chunk_Vec

subroutine Schur_H_Get_Free()
  ! End a series of Schur_H_Get calls: free the arrays of the last batch and bring lambda back to the SR basis.

  call Free_H(lgXC)
  call Free_H(lgBH)
  call Sgm_HCore_Free()
  if ((iVecLC > 0) .and. (.not. LamInC)) then
    call Sgm_Init()
    call SetRange(1,iCaseRL)
    call PTRTOSR(1,iVecLC,iVecLC)
    call BackupVecs(2,iVecLC,LamKeep)
  end if
  iVecLC = 0
  LamInC = .false.

end subroutine Schur_H_Get_Free

function Schur_H_nBatch() result(n)
  ! Number of batches of case H with DirectH_Chunks (0 otherwise).

  integer(kind=iwp) :: n

  n = 0
  if (DirectH_Chunks) n = nBatch

end function Schur_H_nBatch

function Chunk_Cols(iSym,iCase) result(n)
  ! Number of columns of block (iSym,iCase) in the in-core scratch.

  integer(kind=iwp) :: n
  integer(kind=iwp), intent(in) :: iSym, iCase
  integer(kind=iwp) :: jHi, jLo

  call Sgm_HCore_Cols(iSym,iCase,jLo,jHi)
  n = jHi-jLo+1

end function Chunk_Cols

function Grad_Chunkable(NPr) result(OK)
  ! Whether an analytic gradient can take case H in chunks (Schur_DirectH_Begin): a gradient run (also both passes of
  ! MS/XMS/RMS/XDW and NAC gradients), MAXIter > 0, without PROP, serial, and the RHS builder can form case H chunk by
  ! chunk. (DENS is always on
  ! with gradients, see PROCINP_CASPT2; its densities are the gradient densities. Analytic gradients run without
  ! symmetry only, PROCINP_CASPT2, so the consumers of chunks for gradients see nSym = 1; they loop over the symmetries
  ! as the code with whole blocks does.)
  ! NPr  in  number of processes

  logical(kind=iwp) :: OK
  integer(kind=iwp), intent(in) :: NPr

  OK = (do_grad .or. (nStpGrd == 2)) .and. (.not. IFPROP) .and. (MaxIt > 0) .and. (NPr == 1)
  if (OK) OK = RHS_Chunkable()

end function Grad_Chunkable

function Sigder_Acc_Size(IOff) result(n)
  ! Reals that SIGDER keeps for gradients in chunks (budget of Schur_DirectH_Begin, layout of SIGDER): the sigma blocks
  ! (two- and one-electron parts) of all blocks of cases 1-11 that case H couples to, sum of nASup*nISup +
  ! max(1,Cpl_N1) over them (one set: SIGDER forms them once per loop).
  ! IOff  out  optional: offset of block (iSym,iCase) in the accumulator, -1 if it is not kept (the two-electron part
  !            first, then the one-electron part)

  integer(kind=iwp) :: n
  integer(kind=iwp), intent(out), optional :: IOff(8,iCaseRL)
  integer(kind=iwp) :: iCase, iSym, nAS, nIS

  if (present(IOff)) IOff(:,:) = -1
  n = 0
  do iCase=1,iCaseRL
    if ((Cpl_Code(iCaseH1,iCase,.true.) == 0) .and. (Cpl_Code(iCaseH2,iCase,.true.) == 0)) cycle
    do iSym=1,nSym
      if (.not. Cpl_Block(iCase,iSym,nAS,nIS)) cycle
      if (present(IOff)) IOff(iSym,iCase) = n
      n = n+nAS*nIS+max(1,Cpl_N1(iCase,iSym,nIS))
    end do
  end do

end function Sigder_Acc_Size

subroutine Keep_Dots()
  ! At the end of the amplitude equation, for the blocks (with DirectH_Chunks: the chunks) in the in-core scratch (x_H)
  ! and lgBH (b_H): add their dot products to HDotKeep, and b_H.x_H to HDotBX.

  integer(kind=iwp) :: iCase, iSym, lg_X, What

  do iCase=iCaseH1,iCaseH2
    do iSym=1,nSym
      lg_X = Sgm_HCore_Block(iSym,iCase)
      if (lg_X == 0) cycle
      do What=HDot_BX,HDot_BB
        HDotKeep(iSym,iCase,What) = HDotKeep(iSym,iCase,What)+Block_Dot(iSym,iCase,What,lg_X)
      end do
      HDotBX(iSym,iCase) = HDotKeep(iSym,iCase,HDot_BX)
    end do
  end do

end subroutine Keep_Dots

subroutine Print_H_Dots()
  ! At print level DEBUG, at the end of direct case H for an energy: b_H.b_H, b_H.x_H and x_H.x_H per block, to compare
  ! whole blocks with chunks (as kept at the end of the amplitude equation; with chunks summed over them).

  integer(kind=iwp) :: iCase, iSym
  real(kind=wp) :: BB, BX, XX

  write(u6,'(1x,a)') 'HDIRect case-H dot products: symmetry, case, b_H.b_H, b_H.x_H, x_H.x_H'
  do iCase=iCaseH1,iCaseH2
    do iSym=1,nSym
      if (nInDep(iSym,iCase)*nASup(iSym,iCase)*nISup(iSym,iCase) == 0) cycle
      BB = HDotKeep(iSym,iCase,HDot_BB)
      BX = HDotKeep(iSym,iCase,HDot_BX)
      XX = HDotKeep(iSym,iCase,HDot_XX)
      write(u6,'(1x,2i4,3es26.16)') iSym,iCase,BB,BX,XX
    end do
  end do

end subroutine Print_H_Dots

subroutine Keep_Spct()
  ! At the end of the amplitude equation with DirectH, b_H in lgBH and x_H in the in-core scratch (whole blocks or the
  ! chunks of a batch): scan them for the case-H entries of the denominator report (H0Spct_Mod).

  integer(kind=iwp) :: iCase, iSym, jHi, jLo, lg_X

  do iCase=iCaseH1,iCaseH2
    do iSym=1,nSym
      lg_X = Sgm_HCore_Block(iSym,iCase)
      if (lg_X == 0) cycle
      call Blk_Range(iSym,iCase,jLo,jHi)
      call H0Spct_Keep_Block(iSym,iCase,Held(lgBH,iSym,iCase),lg_X,jLo,jHi)
    end do
  end do

end subroutine Keep_Spct

function Block_Dot(iSym,iCase,What,lg_X)
  ! A case-H dot product of block (iSym,iCase) (or of its chunk in the in-core scratch, Blk_Range) with x_H in lg_X
  ! and b_H in lgBH; What: the selectors HDot_* of Schur_H_Dots, or HDot_BB.
  ! iSym, iCase  in  block
  ! What         in  selector
  ! lg_X         in  handle of the array with x_H

  real(kind=wp) :: Block_Dot
  integer(kind=iwp), intent(in) :: iSym, iCase, What, lg_X
  integer(kind=iwp) :: jHi, jLo, lg_T, nAS, nC
  real(kind=wp), external :: RHS_DDot

  call Blk_Range(iSym,iCase,jLo,jHi)
  nAS = nASup(iSym,iCase)
  nC = jHi-jLo+1
  select case (What)
    case (HDot_BX)
      Block_Dot = RHS_DDot(nAS,nC,Held(lgBH,iSym,iCase),lg_X)
    case (HDot_XX)
      Block_Dot = RHS_DDot(nAS,nC,lg_X,lg_X)
    case (HDot_BB)
      Block_Dot = RHS_DDot(nAS,nC,Held(lgBH,iSym,iCase),Held(lgBH,iSym,iCase))
    case default
      call RHS_ALLO(nAS,nC,lg_T)
      call Copy_Block(iSym,iCase,lg_X,lg_T)
      call H_Diag(iSym,iCase,lg_T,What == HDot_XDX)
      Block_Dot = RHS_DDot(nAS,nC,lg_X,lg_T)
      call RHS_FREE(lg_T)
  end select

end function Block_Dot

subroutine Blk_Range(iSym,iCase,jLo,jHi)
  ! Columns of the case-H block (iSym,iCase) that the in-core arrays hold: the chunk in the in-core scratch with
  ! DirectH_Chunks, else the whole block.
  ! iSym, iCase  in   block
  ! jLo, jHi     out  first and last column

  integer(kind=iwp), intent(in) :: iSym, iCase
  integer(kind=iwp), intent(out) :: jLo, jHi

  if (DirectH_Chunks) then
    call Sgm_HCore_Cols(iSym,iCase,jLo,jHi)
  else
    jLo = 1
    jHi = nISup(iSym,iCase)
  end if

end subroutine Blk_Range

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

function Schur_H_Reserve() result(n)
  ! Memory (reals, per process) that HDIRect needs to keep case H in memory as whole blocks (Schur_DirectH_Begin),
  ! bounded from above with nASup for nInDep, which is known only after SBDIAG. The vector store (VecStore_Init) leaves
  ! it free, so that the vectors kept in memory never move case H to disk.

  integer(kind=iwp) :: n
  integer(kind=iwp) :: NH, NPr

  NH = sum(nASup(1:nSym,iCaseH1:iCaseH2)*nISup(1:nSym,iCaseH1:iCaseH2))
  NPr = 1
# ifdef _MOLCAS_MPP_
  if (Is_Real_Par()) NPr = nProcs
# endif
  n = DirectH_MemFactor*NCopy*((NH+NPr-1)/NPr)

end function Schur_H_Reserve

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

subroutine Schur_SGS_Begin(Used)
  ! Start of the PCG of the reduced system S x_R = b_R (cases 1-11, set up by Schur_Setup) with the symmetric Gauss-Seidel
  ! preconditioner in case order (keyword SGSPrec; S. C. Eisenstat,
  ! SIAM J. Sci. Stat. Comput. 2 (1981) 1). With S = D + L + L^T + F (D the diagonal with the shifts, L
  ! the couplings from a lower to a higher case number, F = -H_RH D_H^-1 H_HR the case-H term), M_L = D+L and M_U = D+L^T,
  ! PCG_Iterate runs its iterations with the preconditioner D on A' = M_L^-1 S M_U^-1 (CG on D^1/2 A' D^1/2 is the
  ! SGS-preconditioned CG on S):
  !   A' v = t + M_L^-1 (v + (F-D) t),  t = M_U^-1 v   (Schur_SGS_Apply: backward sweep, F pass, forward sweep)
  !   b' = M_L^-1 b, start x^ = D b' (x0 = M^-1 b)    (here)
  !   x = M_U^-1 x^                                  (Schur_SGS_End)
  ! and stops only when the true residual r = M_L r^ = D r^ + L r^ is below ThrConv (Schur_SGS_True).
  ! A sweep is one Sgm_Upper (L) or Sgm_Lower (L^T) pass per case, in ascending or descending case order, so one A' v reads
  ! the coupling blocks as one Schur_Sigma does. M is positive definite only if D is: if the smallest diagonal element is
  ! not positive (intruders, shifts), the preconditioner is not used (Used false, one line in the output, CASPT2_SGS 0).
  ! Scratch vectors 9 and 10 on LURHS (opened by OpnFls_CASPT2 with SGSPrec): iVecSC the sources in the contravariant
  ! standard representation, iVecSW the covariant accumulator; with case H on disk the F pass uses the case-H part of
  ! iVecSW as its scratch. The Fock blocks of the passes stay set up until Schur_SGS_End.
  ! On entry iVecR_R = b_R; on exit with Used iVecR_R = b', iVecX_R = x^.
  ! Used  out  the SGS preconditioner is used

  logical(kind=iwp), intent(out) :: Used
  real(kind=wp) :: DMin

  nTrueSGS = 0
  DMin = SGS_Min_Diag()
  Used = (DMin > Zero)
  if (.not. Used) then
    if (iPrGlb >= TERSE) write(u6,'(1x,a,es12.4,a)') 'SGS preconditioner not used: diagonal not positive (min D =',DMin, &
                                                     '); the diagonal preconditioner is used'
    call Add_Info('CASPT2_SGS',[Zero],1,1)
    return
  end if
  call Sgm_Init()
  call Sgm_Fock_Setup()
  call SGS_Fwd(iVecR,iVecX,.false.)
  call SetRange(1,iCaseRL)
  call PLCVEC(One,Zero,iVecX,iVecR)
  call PSGMDIA(One,Zero,iVecR,iVecX)

end subroutine Schur_SGS_Begin

subroutine Schur_SGS_Apply(IP,IT)
  ! IT := A' IP = t + M_L^-1 (IP + (F-D) t), t = M_U^-1 IP (see Schur_SGS_Begin); IP unchanged.
  ! IP, IT  in  vectors (SR basis)

  integer(kind=iwp), intent(in) :: IP, IT

  call SGS_Bwd(IP,IT)
  ! F pass: iVecSW := -F t (covariant), F = -H_RH D_H^-1 H_HR, with the sources T t in iVecSC; the case-H passes only.
  ! In chunks H_Batches as in Schur_Sigma. In core and on disk the three calls below are not shared with Schur_Sigma:
  ! there the R-R and the case-H passes run in one sweep (cases 1..MxCase), which keeps S*p at the cost of one sigma.
  call SetRange(1,iCaseRL)
  call RHS_ZERO(iVecSW)
  if (DirectH_Chunks) then
    call H_Batches(iVecSC,iVecSW,-One,.false.)
  else if (HInCore) then
    call Sgm_HCore_Zero()
    call Sgm_Upper(One,iVecSC,iVecSW,iCaseH1,iCaseH2,iVecHCore)
    call Sgm_HCore_Resdia(-One)
    call Sgm_Lower(-One,iVecSC,iVecSW,iCaseH1,iCaseH2,iVecHCore)
  else
    call Sgm_Upper(One,iVecSC,iVecSW,iCaseH1,iCaseH2,iVecSW,ZEROH=.true.)
    call Sgm_Lower(-One,iVecSC,iVecSW,iCaseH1,iCaseH2,iVecSW,-One,RESH=.true.)
  end if
  call SGS_Fwd(IP,IT,.true.)

end subroutine Schur_SGS_Apply

function Schur_SGS_True(IT)
  ! The convergence test of the SGS iterations (PCG_Iterate, when the residual r^ of the preconditioned system is below
  ! ThrConv): IT := the true residual (SGS_True_Res); true if its norm is below ThrConv.
  ! IT  in  vector (SR basis)

  logical(kind=iwp) :: Schur_SGS_True
  integer(kind=iwp), intent(in) :: IT

  call SGS_True_Res(IT)
  Schur_SGS_True = (RTrueSGS < ThrConv)

end function Schur_SGS_True

subroutine Schur_SGS_End(IVECP,IT,TrueInT)
  ! End of the SGS iterations (see Schur_SGS_Begin): x = M_U^-1 x^ into iVecX, the true residual into iVecR and rNorm.
  ! IVECP    in  scratch vector
  ! IT       in  vector with the true residual (if TrueInT), else scratch
  ! TrueInT  in  IT holds the true residual (the iterations converged)

  integer(kind=iwp), intent(in) :: IVECP, IT
  logical(kind=iwp), intent(in) :: TrueInT

  if (.not. TrueInT) call SGS_True_Res(IT)
  call SGS_Bwd(iVecX,IVECP)
  call SetRange(1,iCaseRL)
  call PLCVEC(One,Zero,IVECP,iVecX)
  call PLCVEC(One,Zero,IT,iVecR)
  rNorm = RTrueSGS
  call Sgm_Fock_Free()
  if (iPrGlb >= USUAL) write(u6,'(1X,A,I3,A,ES12.4)') 'SGS preconditioner: ',nTrueSGS,' true-residual checks, final true RNORM', &
                                                      RTrueSGS
  call Add_Info('CASPT2_SGS',[One],1,1)

end subroutine Schur_SGS_End

function SGS_Min_Diag()
  ! The smallest element of the diagonal D of cases 1-11 in the SR basis, with the shifts, as PSGMDIA applies it (SGMDIA
  ! on a column of ones per column of each block; BD, ID from LUSBT, the same on all processes), reduced over the processes

  real(kind=wp) :: SGS_Min_Diag
  integer(kind=iwp) :: iCase, iSym, j, JD, NAS, NIN, NIS
  real(kind=wp), allocatable :: BD(:), Col(:), ID(:)

  SGS_Min_Diag = huge(One)
  do iCase=1,iCaseRL
    do iSym=1,nSym
      NIN = nInDep(iSym,iCase)
      NIS = nISup(iSym,iCase)
      if ((NIN == 0) .or. (NIS == 0)) cycle
      NAS = nASup(iSym,iCase)
      call mma_allocate(BD,NAS,Label='BD')
      call mma_allocate(ID,NIS,Label='ID')
      call mma_allocate(Col,NIN,Label='Col')
      JD = IDBMAT(iSym,iCase)
      call DDAFILE(LUSBT,2,BD,NAS,JD)
      call DDAFILE(LUSBT,2,ID,NIS,JD)
      do j=1,NIS
        Col(:) = One
        call SGMDIA(NIN,1,Col,NIN,BD,ID(j))
        SGS_Min_Diag = min(SGS_Min_Diag,minval(Col))
      end do
      call mma_deallocate(BD)
      call mma_deallocate(ID)
      call mma_deallocate(Col)
    end do
  end do
# ifdef _MOLCAS_MPP_
  if (Is_Real_Par()) call GADGOP_SCAL(SGS_Min_Diag,'min')
# endif

end function SGS_Min_Diag

subroutine SGS_Fwd(IV,IO,WithT)
  ! Forward sweep of the SGS preconditioner (Schur_SGS_Begin): scatter with Sgm_Upper, one source case at a time,
  ! cases ascending. In the SR basis, case by case k: y_k = D_k^-1 (v_k - (T^T w)_k), w += L-coupling of T y_k.
  ! WithT false: IO := M_L^-1 IV (iVecSW is zeroed first).
  ! WithT true:  on entry IO = t and iVecSW = -F t (covariant); on exit IO = t + M_L^-1 (IV + (F-D) t), formed case by
  !              case as y = D^-1 (IV - T^T w) - t, IO := t + y, with y the source of the scatter.
  ! IV, IO  in  vectors (SR basis)
  ! WithT   in  see above

  integer(kind=iwp), intent(in) :: IV, IO
  logical(kind=iwp), intent(in) :: WithT
  integer(kind=iwp) :: k
  real(kind=wp) :: OVLAPS(0:8,0:MxCase)

  if (.not. WithT) then
    call SetRange(1,iCaseRL)
    call RHS_ZERO(iVecSW)
  end if
  do k=1,iCaseRL
    call SetRange(k,k)
    if (WithT) then
      call PTRTOSR(0,iVecSW,iVecSC)
      call PLCVEC(One,-One,IV,iVecSC)
      call PRESDIA(iVecSC,iVecSC,OVLAPS)
      call PLCVEC(-One,One,IO,iVecSC)
      call PLCVEC(One,One,iVecSC,IO)
      if (k < iCaseRL) call PTRTOC(0,iVecSC,iVecSC)
    else
      call PTRTOSR(0,iVecSW,IO)
      call PLCVEC(One,-One,IV,IO)
      call PRESDIA(IO,IO,OVLAPS)
      if (k < iCaseRL) call PTRTOC(0,IO,iVecSC)
    end if
    if (k < iCaseRL) call Sgm_Upper(One,iVecSC,iVecSW,1,iCaseRL,iVecSW,IC1LO=k,IC1HI=k)
  end do
  call SetRange(1,iCaseRL)

end subroutine SGS_Fwd

subroutine SGS_True_Res(IT)
  ! IT := r = M_L r^ = D r^ + L r^ = b - S x, the true residual of the SGS iterations (iVecR holds r^), RTrueSGS its norm
  ! IT  in  vector (SR basis)

  integer(kind=iwp), intent(in) :: IT
  real(kind=wp) :: OVLAPS(0:8,0:MxCase)

  call SetRange(1,iCaseRL)
  call RHS_ZERO(iVecSW)
  call PTRTOC(0,iVecR,iVecSC)
  call Sgm_Upper(One,iVecSC,iVecSW,1,iCaseRL,iVecSW)
  call PTRTOSR(0,iVecSW,IT)
  call PSGMDIA(One,One,iVecR,IT)
  call POVLVEC(IT,IT,OVLAPS)
  RTrueSGS = sqrt(OVLAPS(0,0))
  nTrueSGS = nTrueSGS+1
  if (iPrGlb >= USUAL) write(u6,'(5X,A,ES14.4)') 'true RNORM',RTrueSGS

end subroutine SGS_True_Res

subroutine SGS_Bwd(IV,IO)
  ! Backward sweep of the SGS preconditioner (Schur_SGS_Begin): gather with Sgm_Lower, one target case at a time, cases
  ! descending. IO := M_U^-1 IV; on exit iVecSC = T IO (contravariant, all cases 1-11), the source of the F pass.
  ! IV, IO  in  vectors (SR basis)

  integer(kind=iwp), intent(in) :: IV, IO
  integer(kind=iwp) :: k
  real(kind=wp) :: OVLAPS(0:8,0:MxCase)

  call SetRange(1,iCaseRL)
  call RHS_ZERO(iVecSW)
  do k=iCaseRL,1,-1
    if (k < iCaseRL) call Sgm_Lower(One,iVecSC,iVecSW,1,iCaseRL,IC1LO=k,IC1HI=k)
    call SetRange(k,k)
    call PTRTOSR(0,iVecSW,IO)
    call PLCVEC(One,-One,IV,IO)
    call PRESDIA(IO,IO,OVLAPS)
    call PTRTOC(0,IO,iVecSC)
  end do
  call SetRange(1,iCaseRL)

end subroutine SGS_Bwd

subroutine SetRange(iLo,iHi)
  ! Restrict the vector utilities to cases iLo..iHi.

  integer(kind=iwp), intent(in) :: iLo, iHi

  iVecCaseLo = iLo
  iVecCaseHi = iHi

end subroutine SetRange

end module Schur_Solver
