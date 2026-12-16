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

!***********************************************************************
! Module Fock_Builder: one interface for the two-electron part of Fock-type matrices.
!
!   call Fock_Build(rc,Dens,F,cJ,cK,Opt[,Ext][,SymK])
!
!   F(m) = F(m) + sum_i cJ(m,i)*J[D_i] + cK(m,i)*K[D_i],    m = 1..size(F), i = 1..size(Dens)
!
!   J[D](a,b) = sum_cd (ab|cd) D(c,d),   K[D](a,b) = sum_cd (ac|bd) D(c,d)
!
! The signs are explicit in cK (RHF with the total density: cJ = 1, cK = -1/2). J[D_i] is
! computed at most once, and only if some cJ(:,i) /= 0; likewise K[D_i]. The F(m) are
! incremented: the caller zeroes them. With SymK(m) = .true., F(m) gets the symmetrised exchange
! of the density, cK(m,i)*(K[D_i] + K[D_i]^T).
!
! Examples:
!   RHF (D total):   cJ = [1],             cK = [-1/2]
!   UHF:             densities Dtot = Da+Db (DAO only, J), Xa, Xb (factor orbitals of Da, Db,
!                    X only, K); outputs F(1) = F_alpha, F(2) = F_beta (Fock_Build_JK_Spin):
!                    cJ = |1 0 0|,  cK = |0 -1  0|
!                         |1 0 0|        |0  0 -1|
!                    (a separate exchange output: one more row with cJ = 0 and cK = +1).
!   CASSCF (DI, DA): cJ = |1 0|,  cK = |-1/2   0 |  F(1) = FI, F(2) = FA
!                         |0 1|        |  0  -1/2|
!
! Densities (type Fock_Dens, filled only by Fock_Dens_Set):
!   Sym   irrep of D (Sym /= 1: e.g. a kappa-rotated density). J[D] = 0 for Sym /= 1.
!   DAO   AO density. 'TRI' (lower triangle per irrep, off-diagonal elements doubled) if the
!         density is symmetric (Y absent) with Sym = 1, else 'REC' with SB(iS) the block
!         a in iS, b in Mul(iS,Sym) (nBas(iS) x nBas(Mul(iS,Sym))).
!   X, Y  LK factor orbitals: D(a,b) = sum_k X(a,k) Y(b,k); X%SB(iS)%A2(nBas(iS),>=nX(iS)),
!         Y%SB(iS)%A2(nBas(Mul(iS,Sym)),>=nX(iS)) (the first nX(iS) columns are used).
!         Y absent: Y = X (symmetric density).
!         Contract: DAO = X Y^T (with the 'TRI' doubling) if both are given; checked under
!         _DEBUGPRINT_.
!   YNorm with Y (required, >= 0): the size of the generator of Y (MCLR: the Frobenius norm of
!         kappa). Used only by the LK screening (Opt%LKOrbCut), see below.
!   XVec_Mode, XVec_Lu(8)  the cache of the X-half-transformed vectors (amendment A2bis), LK only:
!         XVec_None (default): the vectors are screened as usual; XVec_Uncut: the vectors of X are
!         computed for all orbitals and shells without the b-cut (what a cache holds), nothing
!         stored; XVec_Store: the same, and written to XVec_Lu; XVec_Read: read from XVec_Lu where
!         the cache is valid for this call, else recomputed (uncut). At most one density per call
!         uses the cache. Layout per unit XVec_Lu(jSym), all words real:
!           header (XHdr_Fix + 2*MaxRed words at address 0, the layout shared with the Ext_Vec
!             cache, module Fock_Build_LK_Mod): version (2), kind (1 = XVec), nSym, nBas(8),
!             NumCho(jSym), nX(8), per irrep the fingerprint of X(:,1:nX) (sum, sum of squares, and
!             the sum weighted by position, which sees permutations and sign changes), the
!             "recompute noted" flag, JRED1, JRED2, and per reduced set JRED its nVec and nVrs;
!             the writer first writes a header of kind 0 (invalid) and the full one after the
!             vectors, so a writer that stops half-way leaves no valid header;
!           then per reduced set, batch and orbital symmetry kSym (lSym = Mul(jSym,kSym) >= kSym)
!             one record with the whole X block of the batch (LK_XVec_IO), at the address
!             header + nPerVec*(vectors of the earlier reduced sets and batches) + the offset of the
!             symmetry block, nPerVec = sum_kSym nBas(lSym)*nX(kSym).
!         Valid for a reader if version, kind, nSym, nBas, NumCho, nX and the fingerprint
!         (relative 1e-12) agree, and for a reduced set also its nVec and nVrs (the batch
!         structure); a header of version 1 (before the Ext_Vec header) is invalid, i.e. the
!         vectors are recomputed, never read wrongly. An
!         invalid reduced set is recomputed with the same uncut vectors; the first recompute of a
!         run (flag in the header) prints a line and gives the Add_Info label FOCK_XVEC_RECOMPUTE
!         once. The caller owns the units. The fingerprint does not see every change of X (the sum
!         of squares is invariant under rotations): writer and reader must belong to one run with
!         the same X (MCLR: read22_2 writes, rint_generic reads).
! Required members: DAO for J (density with a nonzero cJ column) and, on the full/reduced
! Cholesky and conventional backends, also for K; X (and Y for a non-symmetric density) for the
! LK exchange (backend Fock_ChoLK, density with a nonzero cK column). A density used only for
! the LK exchange needs no DAO.
! The members are pointers to the caller's arrays (which need the target attribute); nothing is
! copied, and a Fock_Dens must not be used after those arrays are deallocated.
!
! Outputs F(m): 'REC' (blocked as DAO for Sym /= 1) is required if any contributing
! density is non-symmetric or has Sym /= 1; otherwise 'TRI' or 'REC' (full square) are
! both accepted. All densities contributing to one F(m) have the same Sym. With SymK(m) and
! Sym /= 1, the K^T contribution of block (iS,Mul(iS,Sym)) goes into SB(Mul(iS,Sym))
! (transposed).
!
! LK screening options (Fock_Opt): LKExactBound (exact shell bound, SCF; non-exact, CASSCF and
! MCLR) and LKOrbCut. With LKOrbCut the vectors are cut per orbital k and set by LK_ThrV (module
! Cho_LK_Kernels) instead of one threshold thrv, and the thresholds of a density are, with
! LKThr = Cho_LK_ScreeningThreshold(dFmat), n = sum(nX) and N = all reduced-set elements (the
! defaults of dmpk and nScreen: see Fock_Opt and Fock_Build):
!   tau = LKThr/n*min(dmpk,YNorm)/N,  xtau(X) = sqrt(LKThr/n*dmpk)/sqrt(N),
!   xtau(Y) = sqrt(LKThr/n*dmpk)*YNorm/sqrt(N)   (with Y; YNorm absent: min(dmpk,YNorm) = dmpk)
! (/N only with the Cholesky option Estimate). A density with Y needs LKOrbCut (the pair screening
! of two sets is defined only with the per-orbital cut). Exchange of a density with a REC output
! is accumulated in square shell-pair blocks; all exchange outputs of one call are then REC.
!
! Return codes: Fock_OK, Fock_ErrInput (inconsistent input, message on u6), Fock_ErrMem,
! Fock_ErrIO. Fock_Build does not call Abend for input errors.
!
! Densities and outputs may be empty (size(Dens) = 0, size(F) = 0): then only the extras are
! computed (e.g. MCLR's preconditioner integrals, Ext_IntJK2).
!
! Extra Ext_IntJK2 (exact, unscreened: all Cholesky vectors, no LK cuts):
!   J^tu(p,q) = (pq|tu),   K^tu(p,q) = (pt|qu)
! for t, u in the set A (Ext%A%SB(iS)%A2(nA(iS),nBas(iS)), orbital first, as for Ext_IntPWXY)
! and p, q in the columns iP0(iS)+1..iP0(iS)+nP(iS) of P (Ext%P%SB(iS)%A2(nBas(iS),>=iP0+nP)),
! in the MO basis. Ext%Pairs selects the pairs t <= u: JK2_Pairs_Lower (sym(t) = sym(u)),
! JK2_Pairs_Diag (t = u), JK2_Pairs_All (also sym(t) /= sym(u), for SO-SCI). Ext%iU0(iS)
! (default 0 = all) restricts the pairs to u = iU0+1..nA (t from 1; A holds the orbitals
! 1..nA): consecutive u ranges give consecutive slices of the records of all u, so a caller can
! split a large set over several calls. Memory: Res (Fock_Extra_Size) plus the accumulators
! (Fock_Extra_Work) of all JK2 extras may take at most Fock_JK2_MemFrac of the free memory (else
! Fock_ErrMem with a message); callers that batch size their calls with the same two queries and
! fraction. J^ut = J^tu, K^ut(p,q) = K^tu(q,p) are not stored. Layout of Res (one record per
! pair, J blocks then K blocks per irrep of p): module Cho_JK2. Known gap: nSym > 1 is
! implemented but untested (MCLR with Cholesky is C1 only); the symmetry test is owed by the
! first user with nSym > 1 (SO-SCI, additional/878: D2h against C1).
!
! Extra Ext_FockAct (exact, unscreened), with the active orbitals A (A%SB(iS)%A2(nA,nBas), orbital
! first), optionally their kappa-rotated set A2 (same layout), the active density D
! (D%SB(iS)%A2(nA,nA)) and the 2-RDM G2 (the unfolded layout of FockAct_G2Off):
!   Res = F(a,b) = Jt(ab) + Kt(a,b) + Kt(b,a)  (AO, REC per irrep, Sym = 1), with
!   Jt = 2 sum_J L(ab,J) sum_vw L(v,w~,J) D(v,w),  Kt(a,b) = -1/2 sum_vJ L(a,v,J)' L(v~,b,J),
!   L(a,v,J)' = sum_v' L(v',a,J) D(v',v), w~/v~ in A2 (in A if A2 is absent);
! i.e. the active Fock matrix of MCLR (ChoFock) before its MO transformation. In the same pass
! and from the same active vectors (one handler, FockAct_Batch, in its fixed order):
!   Ext_Q with A, G2 (A2 absent): Q(p,a) = sum_b P(b,p) Q1(b,a), Q1(b,w) = sum_vJ L(v,b,J) L~(v,w,J),
!       L~(v,w,J) = sum_xy G2(vw,xy) L(x,y,J);
!   Ext_Q with A2 (C1 only): the one-index-transformed Q~(p,a) = sum_b P(b,p) Q2(b,a),
!       Q2 = 2 sum L(v,b,J) [G2 L(v~,w,J)] + sum L(v~,b,J) L~(v,w,J);
!   Ext_IntTUVX with Layout = TUVX_Blocks: (tu|v x~) (x~ in A2, in A if absent) in raw blocks;
!   Ext_Vec with A and Vec_Mode = XVec_Store/XVec_Read: the vectors L(v,b,J) of A to/from Ext%Lu
!       (record layout below) instead of transforming them.
! These must have the same A (and A2) as the Ext_FockAct; Ext_FockAct carries D and G2, Ext_Q its
! P (nBas x >= nP). Reduction over the processes: the Res of Ext_IntJK2 and of the active group
! are summed inside Fock_Build; the outputs F are not, nor is the Res of Ext_IntPWXY (its caller,
! tractl2, sums it with FI and FA).
!
! Backends (chosen by Fock_Backend from Opt%Backend): LK (Fock_Build_LK, module
! Fock_Build_LK_Mod), full and reduced Cholesky (P3), conventional (P4); direct is reserved.
! Backends not implemented yet return Fock_ErrInput. The LK backend supports the extras
! Ext_IntPWXY (one), Ext_IntJK2 (any number) and the active group above (one Ext_FockAct); not
! the packed Ext_IntTUVX or a standalone Ext_Q/Ext_Vec (P2). Densities with Y and square
! exchange (REC outputs) with any nSym (the batched kernels transpose the vectors stored for
! sym(l) < sym(k)); densities with Sym /= 1 and the vector cache only for nSym = 1 (MCLR with
! Cholesky is C1 only); returns Fock_ErrInput otherwise.
!
! Record layout of the half-transformed vectors (Ext_Vec and XVec_Lu share it): unit Lu(jSym)
! holds, for every Cholesky vector J of symmetry jSym in the order of the vector file, and for
! each irrep iS with b in iS, the block L(k,b,J), k = 1..nP(Mul(iS,jSym)), b = 1..nBas(iS),
! k fastest (the layout of the active vectors on LuAChoVec in MCLR). For Ext_Vec the records
! follow a header of XHdr_Fix + 2*MaxRed words at address 0: the XVec header layout above with
! kind 2 (Ext_Vec), nA as nX, the fingerprint of A(1:nA,:), no batch words (the records are
! positional per vector, so the batching does not matter). Written as for XVec (kind 0 first,
! the full header after the vectors). A reader (XVec_Read) checks it per vector symmetry; if it
! is invalid, the vectors of A of that symmetry are recomputed from the Cholesky vectors as the
! writer did (the same values), the cache is not rewritten, and the first recompute of a run
! prints a line and gives the Add_Info label FOCK_AVEC_RECOMPUTE once.
!***********************************************************************

module Fock_Builder

use Fock_Types, only: DSBA_REC, Ext_FockAct, Ext_IntJK2, Ext_IntPWXY, Ext_IntTUVX, Ext_Q, Ext_Vec, Fock_Auto, Fock_ChoFull, &
                      Fock_ChoLK, Fock_ChoRed, Fock_Conv, Fock_Dens, Fock_Dens_Set, Fock_Direct, Fock_ErrInput, Fock_ErrIO, &
                      Fock_ErrMem, Fock_Extra, Fock_Extra_Size, Fock_Extra_Work, Fock_JK2_MemFrac, Fock_nThreads, Fock_OK, &
                      Fock_Opt, JK2_Pairs_All, JK2_Pairs_Diag, JK2_Pairs_Lower, TUVX_Blocks, TUVX_Packed, XVec_None, XVec_Read, &
                      XVec_Store, XVec_Uncut
use Fock_Build_LK_Mod, only: Fock_Build_LK
use Fock_util_global, only: dmpk, Nscreen
use Data_Structures, only: DSBA_Type
use Constants, only: Zero, One
use Definitions, only: wp, iwp, u6

implicit none
private

public :: Ext_FockAct, Ext_IntJK2, Ext_IntPWXY, Ext_IntTUVX, Ext_Q, Ext_Vec, Fock_Auto, Fock_Build, Fock_Build_JK, &
          Fock_Build_JK_Spin, Fock_ChoFull, Fock_ChoLK, Fock_ChoRed, Fock_Conv, Fock_Dens, Fock_Dens_Set, Fock_Direct, &
          Fock_ErrInput, Fock_ErrIO, Fock_ErrMem, Fock_Extra, Fock_Extra_Size, Fock_Extra_Work, Fock_JK2_MemFrac, Fock_nThreads, &
          Fock_OK, Fock_Opt, JK2_Pairs_All, JK2_Pairs_Diag, JK2_Pairs_Lower, TUVX_Blocks, TUVX_Packed, XVec_None, XVec_Read, &
          XVec_Store, XVec_Uncut

contains

!***********************************************************************
subroutine Fock_Build(rc,Dens,F,cJ,cK,Opt,Ext,SymK)
! The entry point; see the module header for the definition of F(m) and all layouts.
!   rc      (out)    Fock_OK or an error code
!   Dens    (in)     the densities, nDen = size(Dens)
!   F       (inout)  the outputs, nOut = size(F), incremented
!   cJ, cK  (in)     coefficients (nOut,nDen)
!   Opt     (in)     options (backend, LK screening, threads, memory, timing); the LK defaults
!                    (nScreen, dmpk < 0) are resolved here into a local copy (see Fock_Opt)
!   Ext     (inout)  optional extra requests; Res and the units are written
!   SymK    (in)     optional (nOut): symmetrised exchange for output m

  integer(kind=iwp), intent(out) :: rc
  type(Fock_Dens), intent(in) :: Dens(:)
  type(DSBA_Type), intent(inout) :: F(:)
  real(kind=wp), intent(in) :: cJ(:,:), cK(:,:)
  type(Fock_Opt), intent(in) :: Opt
  type(Fock_Extra), intent(inout), optional :: Ext(:)
  logical(kind=iwp), intent(in), optional :: SymK(:)
  integer(kind=iwp) :: Backend, i, m, nDen, nOut, nRes, SymM
  type(Fock_Opt) :: OptR

  rc = Fock_ErrInput

  ! LK screening defaults: nScreen < 0 and dmpk < 0 take the values of the running program's
  ! Cholesky input (keywords SCRN and DMPK, module Fock_util_global), else the initializers of
  ! that module; in RASSCF this includes CHO_CAS_DRV's 1e-2 reduction of dmpk. 0 is a legal value.
  ! dFmat < 0 needs no default: Cho_LK_ScreeningThreshold then applies no damping.
  OptR = Opt
  if (OptR%nScreen < 0) OptR%nScreen = Nscreen
  if (OptR%dmpk < Zero) OptR%dmpk = dmpk

  nDen = size(Dens,kind=iwp)
  nOut = size(F,kind=iwp)
  if ((size(cJ,1,kind=iwp) /= nOut) .or. (size(cJ,2,kind=iwp) /= nDen) .or. (size(cK,1,kind=iwp) /= nOut) .or. &
      (size(cK,2,kind=iwp) /= nDen)) then
    write(u6,*) 'Fock_Build: cJ/cK must be nOut x nDen = ',nOut,' x ',nDen
    return
  end if
  if (present(SymK)) then
    if (size(SymK,kind=iwp) /= nOut) then
      write(u6,*) 'Fock_Build: SymK must have nOut = ',nOut,' elements'
      return
    end if
  end if
  do i=1,nDen
    if (.not. (associated(Dens(i)%DAO) .or. associated(Dens(i)%X))) then
      write(u6,*) 'Fock_Build: density ',i,' not set (use Fock_Dens_Set)'
      return
    end if
    if (any(cJ(:,i) /= Zero) .and. (.not. associated(Dens(i)%DAO))) then
      write(u6,*) 'Fock_Build: density ',i,' needs the AO density DAO for J'
      return
    end if
  end do

  ! storage and symmetry of each output
  do m=1,nOut
    SymM = 0
    do i=1,nDen
      if ((cJ(m,i) == Zero) .and. (cK(m,i) == Zero)) cycle
      if (SymM == 0) SymM = Dens(i)%Sym
      if (Dens(i)%Sym /= SymM) then
        write(u6,*) 'Fock_Build: output ',m,' mixes densities of different symmetry'
        return
      end if
      if ((Dens(i)%Sym /= 1) .or. associated(Dens(i)%Y)) then
        if (F(m)%iCase /= DSBA_REC) then
          write(u6,*) 'Fock_Build: output ',m,' needs REC storage (non-symmetric density or Sym /= 1)'
          return
        end if
      end if
    end do
    if ((SymM > 1) .and. (F(m)%nSym > 1)) then
      ! known gap: no test for Sym /= 1 with symmetry yet
      write(u6,*) 'Fock_Build: densities with Sym /= 1 and nSym > 1 are not supported yet'
      return
    end if
  end do

  if (present(Ext)) then
    do i=1,size(Ext,kind=iwp)
      nRes = Fock_Extra_Size(Ext(i))
      if (nRes < 0) then
        write(u6,*) 'Fock_Build: extra ',i,' has an unknown or unimplemented kind ',Ext(i)%Kind
        return
      end if
      if (nRes > 0) then
        if (.not. associated(Ext(i)%Res)) then
          write(u6,*) 'Fock_Build: extra ',i,' has no result array Res'
          return
        end if
        if (size(Ext(i)%Res,kind=iwp) /= nRes) then
          write(u6,*) 'Fock_Build: extra ',i,': size(Res) /= Fock_Extra_Size = ',nRes
          return
        end if
      end if
    end do
  end if

  Backend = Fock_Backend(OptR)

  ! required members per backend: the LK exchange needs the factor orbitals, the other
  ! backends the AO density
  do i=1,nDen
    if (all(cK(:,i) == Zero)) cycle
    if ((Backend == Fock_ChoLK) .and. (.not. associated(Dens(i)%X))) then
      write(u6,*) 'Fock_Build: density ',i,' needs factor orbitals X for the LK exchange'
      return
    else if ((Backend /= Fock_ChoLK) .and. (.not. associated(Dens(i)%DAO))) then
      write(u6,*) 'Fock_Build: density ',i,' needs the AO density DAO for K on this backend'
      return
    end if
  end do

  select case (Backend)
    case (Fock_ChoLK)
      if (.not. LK_Supported(Dens,F,cK,OptR,Ext,SymK)) return
      call Fock_Build_LK(rc,Dens,F,cJ,cK,OptR,Ext,SymK)
    case default
      ! the backends are added phase by phase (LK in P1, full/reduced Cholesky in P3,
      ! conventional in P4); none is implemented yet
      write(u6,*) 'Fock_Build: backend ',Backend,' not implemented yet'
      rc = Fock_ErrInput
  end select

end subroutine Fock_Build

!***********************************************************************
function LK_Supported(Dens,F,cK,Opt,Ext,SymK)
! .true. if the LK backend supports this call (see the module header); else a message on u6.
! The general checks of Fock_Build have passed.

  logical(kind=iwp) :: LK_Supported
  type(Fock_Dens), intent(in) :: Dens(:)
  type(DSBA_Type), intent(in) :: F(:)
  real(kind=wp), intent(in) :: cK(:,:)
  type(Fock_Opt), intent(in) :: Opt
  type(Fock_Extra), intent(in), optional :: Ext(:)
  logical(kind=iwp), intent(in), optional :: SymK(:)
  integer(kind=iwp) :: i, iFA, m, nSym
  logical(kind=iwp) :: KRec, KTri, NeedP

  LK_Supported = .false.
  nSym = 0
  do i=1,size(Dens,kind=iwp)
    if (associated(Dens(i)%X)) nSym = max(nSym,Dens(i)%X%nSym)
    if (associated(Dens(i)%DAO)) nSym = max(nSym,Dens(i)%DAO%nSym)
  end do
  do m=1,size(F,kind=iwp)
    nSym = max(nSym,F(m)%nSym)
  end do

  ! densities: two sets (Y) need the per-orbital cut; at most one uses the vector cache
  do i=1,size(Dens,kind=iwp)
    if (associated(Dens(i)%Y) .and. (.not. Opt%LKOrbCut)) then
      write(u6,*) 'Fock_Build: density ',i,': a density with Y needs Opt%LKOrbCut in the LK backend'
      return
    end if
    if ((Dens(i)%XVec_Mode /= XVec_None) .and. all(cK(:,i) == Zero)) then
      write(u6,*) 'Fock_Build: density ',i,': XVec_Mode without exchange'
      return
    end if
  end do
  if (count(Dens(:)%XVec_Mode /= XVec_None,kind=iwp) > 1) then
    write(u6,*) 'Fock_Build: at most one density may use the vector cache (XVec_Mode)'
    return
  end if

  ! exchange outputs: all REC (square exchange) or all TRI
  KRec = .false.
  KTri = .false.
  do m=1,size(F,kind=iwp)
    if (all(cK(m,:) == Zero)) cycle
    if (F(m)%iCase == DSBA_REC) then
      KRec = .true.
    else
      KTri = .true.
    end if
  end do
  if (KRec .and. KTri) then
    write(u6,*) 'Fock_Build: the LK backend needs all exchange outputs of a call in the same storage (REC or TRI)'
    return
  end if
  if (present(SymK)) then
    do m=1,size(F,kind=iwp)
      if (SymK(m) .and. (F(m)%iCase /= DSBA_REC)) then
        write(u6,*) 'Fock_Build: output ',m,': SymK needs REC storage in the LK backend'
        return
      end if
    end do
  end if
  if ((nSym > 1) .and. (any(Dens(:)%Sym /= 1) .or. any(Dens(:)%XVec_Mode /= XVec_None))) then
    write(u6,*) 'Fock_Build: Sym /= 1 or the vector cache (XVec_Mode) need nSym = 1 in the LK backend (for now)'
    return
  end if

  if (present(Ext)) then
    ! at most one (pw|xy), any number of JK2, and at most one active group
    if (count(Ext(:)%Kind == Ext_IntPWXY,kind=iwp) > 1) then
      write(u6,*) 'Fock_Build: the LK backend supports one Ext_IntPWXY'
      return
    end if
    if (count(Ext(:)%Kind == Ext_FockAct,kind=iwp) > 1) then
      write(u6,*) 'Fock_Build: the LK backend supports one Ext_FockAct'
      return
    end if
    iFA = 0
    do i=1,size(Ext,kind=iwp)
      if (Ext(i)%Kind == Ext_FockAct) iFA = i
    end do
    do i=1,size(Ext,kind=iwp)
      if (.not. associated(Ext(i)%A)) then
        write(u6,*) 'Fock_Build: extra ',i,' needs the orbital set A'
        return
      end if
      do m=1,Ext(i)%A%nSym
        if ((Ext(i)%nA(m) > 0) .and. (size(Ext(i)%A%SB(m)%A2,1,kind=iwp) /= Ext(i)%nA(m))) then
          write(u6,*) 'Fock_Build: extra ',i,': A must be nA x nBas, irrep ',m
          return
        end if
      end do
      NeedP = .true.
      select case (Ext(i)%Kind)
        case (Ext_IntPWXY)
          if (any(Ext(i)%iP0(:) /= 0) .or. any(Ext(i)%iU0(:) /= 0)) then
            write(u6,*) 'Fock_Build: Ext_IntPWXY does not use iP0 or iU0'
            return
          end if
        case (Ext_IntJK2)
        case (Ext_FockAct)
          NeedP = .false.
          if (.not. (associated(Ext(i)%D) .and. associated(Ext(i)%G2))) then
            write(u6,*) 'Fock_Build: Ext_FockAct needs the active density D and the 2-RDM G2'
            return
          end if
          if (associated(Ext(i)%A2) .and. (Ext(i)%A%nSym > 1)) then
            write(u6,*) 'Fock_Build: Ext_FockAct with a rotated set A2 needs nSym = 1 (for now)'
            return
          end if
        case (Ext_Q,Ext_IntTUVX,Ext_Vec)
          NeedP = Ext(i)%Kind == Ext_Q
          if (iFA == 0) then
            write(u6,*) 'Fock_Build: extra ',i,' (kind ',Ext(i)%Kind,') needs an Ext_FockAct in the LK backend (for now)'
            return
          end if
          if (.not. associated(Ext(i)%A,Ext(iFA)%A)) then
            write(u6,*) 'Fock_Build: extra ',i,' must have the A of the Ext_FockAct'
            return
          end if
          if (associated(Ext(i)%A2) .and. (.not. associated(Ext(i)%A2,Ext(iFA)%A2))) then
            write(u6,*) 'Fock_Build: extra ',i,' must have no A2 or the A2 of the Ext_FockAct'
            return
          end if
          if ((Ext(i)%Kind == Ext_IntTUVX) .and. (Ext(i)%Layout /= TUVX_Blocks)) then
            write(u6,*) 'Fock_Build: the LK backend supports Ext_IntTUVX only with Layout = TUVX_Blocks (for now)'
            return
          end if
          if ((Ext(i)%Kind == Ext_Vec) .and. (Ext(i)%Vec_Mode /= XVec_Store) .and. (Ext(i)%Vec_Mode /= XVec_Read)) then
            write(u6,*) 'Fock_Build: Ext_Vec needs Vec_Mode = XVec_Store or XVec_Read'
            return
          end if
        case default
          write(u6,*) 'Fock_Build: extra kind ',Ext(i)%Kind,' is not supported by the LK backend'
          return
      end select
      if (NeedP) then
        if (.not. associated(Ext(i)%P)) then
          write(u6,*) 'Fock_Build: extra ',i,' needs the orbital set P'
          return
        end if
        do m=1,Ext(i)%A%nSym
          if ((Ext(i)%nP(m) > 0) .and. (size(Ext(i)%P%SB(m)%A2,2,kind=iwp) < Ext(i)%iP0(m)+Ext(i)%nP(m))) then
            write(u6,*) 'Fock_Build: extra ',i,': P must be nBas x (>= iP0+nP), irrep ',m
            return
          end if
        end do
      end if
    end do
    if ((count(Ext(:)%Kind == Ext_Vec,kind=iwp) > 1) .or. (count(Ext(:)%Kind == Ext_IntTUVX,kind=iwp) > 1) .or. &
        (count([(((Ext(i)%Kind == Ext_Q) .and. associated(Ext(i)%A2)),i=1,size(Ext,kind=iwp))],kind=iwp) > 1) .or. &
        (count([(((Ext(i)%Kind == Ext_Q) .and. (.not. associated(Ext(i)%A2))),i=1,size(Ext,kind=iwp))],kind=iwp) > 1)) then
      write(u6,*) 'Fock_Build: the LK backend supports one Ext_Vec, one Ext_IntTUVX and one Ext_Q with and one without A2'
      return
    end if
  end if

  LK_Supported = .true.

end function LK_Supported

!***********************************************************************
subroutine Fock_Build_JK(rc,F,nBas,D,X,nX,fK,Opt)
! Convenience entry for one totally symmetric density given both as the AO density D (for J)
! and as factor orbitals X with D = X X^T (for the exchange):
!   F(1) = F(1) + J[D] + fK*K[D]
! i.e. Fock_Build with one density, one output, cJ = 1, cK = fK (fK has the sign: RHF with the
! total density and X from its Cholesky decomposition: fK = -1/2).
!   rc (out); F(1) (inout, TRI); nBas(1:nSym) (in); D (in, TRI), X (in, nBas x >=nX), nX(8) (in);
!   fK (in); Opt (in)

  integer(kind=iwp), intent(out) :: rc
  type(DSBA_Type), intent(inout) :: F(:)
  integer(kind=iwp), intent(in) :: nBas(:), nX(8)
  type(DSBA_Type), target, intent(in) :: D, X
  real(kind=wp), intent(in) :: fK
  type(Fock_Opt), intent(in) :: Opt
  real(kind=wp) :: cJ(1,1), cK(1,1)
  type(Fock_Dens) :: Dens(1)

  call Fock_Dens_Set(Dens(1),1,nBas,rc,DAO=D,X=X,nX=nX)
  if (rc /= Fock_OK) return
  cJ(1,1) = One
  cK(1,1) = fK
  call Fock_Build(rc,Dens,F,cJ,cK,Opt)

end subroutine Fock_Build_JK

!***********************************************************************
subroutine Fock_Build_JK_Spin(rc,F,nBas,D,Xa,nXa,Xb,nXb,fK,Opt)
! Convenience entry for two spin (or other) components a, b with a common Coulomb density D:
!   F(1) = F(1) + J[D] + fK*K[Xa Xa^T],   F(2) = F(2) + J[D] + fK*K[Xb Xb^T]
! i.e. Fock_Build with three densities (D for J only; Xa, Xb for K only) and two outputs:
!   cJ = |1 0 0|,  cK = |0 fK  0|
!        |1 0 0|        |0  0 fK|
! (UHF: D = Da+Db, Xa/Xb the factor orbitals of Da/Db, fK = -1).
!   rc (out); F(1:2) (inout, TRI); nBas(1:nSym) (in); D (in, TRI); Xa, Xb (in, nBas x >=nXa/nXb),
!   nXa(8), nXb(8) (in); fK (in); Opt (in)

  integer(kind=iwp), intent(out) :: rc
  type(DSBA_Type), intent(inout) :: F(:)
  integer(kind=iwp), intent(in) :: nBas(:), nXa(8), nXb(8)
  type(DSBA_Type), target, intent(in) :: D, Xa, Xb
  real(kind=wp), intent(in) :: fK
  type(Fock_Opt), intent(in) :: Opt
  real(kind=wp) :: cJ(2,3), cK(2,3)
  type(Fock_Dens) :: Dens(3)

  call Fock_Dens_Set(Dens(1),1,nBas,rc,DAO=D)
  if (rc == Fock_OK) call Fock_Dens_Set(Dens(2),1,nBas,rc,X=Xa,nX=nXa)
  if (rc == Fock_OK) call Fock_Dens_Set(Dens(3),1,nBas,rc,X=Xb,nX=nXb)
  if (rc /= Fock_OK) return
  cJ(:,:) = Zero
  cJ(:,1) = One
  cK(:,:) = Zero
  cK(1,2) = fK
  cK(2,3) = fK
  call Fock_Build(rc,Dens,F,cJ,cK,Opt)

end subroutine Fock_Build_JK_Spin

!***********************************************************************
function Fock_Backend(Opt)
! The one place where the backend is chosen. Fock_Auto: Cholesky/RI LK if the RunFile says
! that Cholesky/RI is used (DecideOnCholesky), else conventional. Any explicit choice is
! returned as is.

  integer(kind=iwp) :: Fock_Backend
  type(Fock_Opt), intent(in) :: Opt
  logical(kind=iwp) :: DoCholesky

  Fock_Backend = Opt%Backend
  if (Fock_Backend == Fock_Auto) then
    call DecideOnCholesky(DoCholesky)
    if (DoCholesky) then
      Fock_Backend = Fock_ChoLK
    else
      Fock_Backend = Fock_Conv
    end if
  end if

end function Fock_Backend

end module Fock_Builder
