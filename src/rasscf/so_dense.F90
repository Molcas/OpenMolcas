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
!  SO_Dense
!
!> @brief
!>   Dense reference implementation of the second-order (Werner-Meyer-
!>   Knowles) energy expansion for fixed CI coefficients.
!>
!> @details
!> Everything in one global orbital index (all irreps, correlated
!> orbitals; irrep by irrep: inactive, active, secondary), symmetry
!> blocks expanded. Meant for validation (finite differences) and as
!> the reference for an optimized implementation; memory n_occ^2 n_orb^2.
!>
!> Notation (Kreplin, Knowles, Werner, JCP 150, 194106 (2019)):
!>   J^kl_rs = (rs|kl), K^kl_rs = (rk|sl), k, l occupied,
!>   F^c = FI (inactive Fock), F = FI + FA,
!>   A_ri = 2 F_ri,  A_rt = sum_u FI_ru D_ut + sum_uvw (ru|vw) G_ut,vw,  A_ra = 0,
!>   E(R) = E0 + sum_rk T_rk [2 A_rk + sum_sl G^kl_rs T_sl],  T = R + R^2/2 + ...
!> with G^kl of Eqs. (13)-(16) and the 2-RDM G_tu,vx normalized as
!> E2 = 1/2 sum (tu|vx) G_tu,vx.

module SO_Dense

use rasscf_global, only: CBLBM, KSDFT, NACPAR, NACPR2, RFpert
use Fock_util_global, only: dmpK, DoCholesky, nScreen
use SO_Integrals, only: nOccSO, nOrbSO, SO_Get_J, SO_Get_K, SO_Integrals_Free, SO_Integrals_Need, SO_Spaces, SO_Transform
use Index_Functions, only: iTri, nTri_Elem
use OneDat, only: sNoNuc, sNoOri
use Orbital_Spaces, only: nAsh, nBas, nFro, nIsh, nSym, nTot1, nTot2
#ifdef _MOLCAS_MPP_
use Para_Info, only: Is_Real_Par, nProcs
#endif
use BLAS_wrappers, only: dgemm_, dgemv_
use LAPACK_wrappers, only: dsyev_
use Fock_Builder, only: Ext_IntJK2, Ext_IntPWXY, Fock_Build, Fock_Build_JK, Fock_ChoLK, Fock_Dens, Fock_Dens_Set, Fock_Extra, &
                        Fock_Extra_Size, Fock_OK, Fock_Opt, JK2_Pairs_All
use Data_Structures, only: Allocate_DT, Deallocate_DT, DSBA_Type
use Symmetry_Info, only: Mul
use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Zero, One, Two, Four, Half, Quart
use Definitions, only: wp, iwp

implicit none
private

!> Orbital bookkeeping and the fixed densities
integer(kind=iwp) :: nAct = 0, nOcc = 0, nOrbT = 0
!> irrep blocks of the global orbital index
integer(kind=iwp) :: iOffB(8) = 0, nOrbB(8) = 0, nSymB = 0
!> Typ: orbital type of each orbital (Typ_Frozen, Typ_Inact, Typ_Act, Typ_Sec;
!> the order of the subspaces within an irrep, so Typ <= Typ_Inact = doubly
!> occupied, Typ <= Typ_Act = occupied); built in SO_Dense_Setup
integer(kind=iwp), parameter :: Typ_Frozen = 0, Typ_Inact = 1, Typ_Act = 2, Typ_Sec = 3
integer(kind=iwp), allocatable :: Act(:), ActOf(:), Occ(:), OccOf(:), SymOf(:), Typ(:)
real(kind=wp), allocatable :: Dact(:,:), Gam(:,:,:,:)

!> Integral-dependent quantities for the current orbitals. JM(:,:,k,l) = J^kl,
!> KM(:,:,k,l) = K^kl for all occupied pairs (k, l = OccOf), or, in the
!> compact mode of SO-SCI (SO_Orbitals with FI_AO), for the active pairs only
!> (k, l = ActOf); Slot gives the pair index of an orbital in both
real(kind=wp) :: E_Core = Zero, E_Cur = Zero
logical(kind=iwp) :: Compact = .false.
real(kind=wp), allocatable :: AM(:,:), FA(:,:), FI(:,:), H(:,:), JM(:,:,:,:), KM(:,:,:,:)
!> the orbitals of the integrals (SO_Orbitals), for the Fock builds of SO_HessVec_Fock
real(kind=wp), allocatable :: CMO_Cur(:)
!> LK damping that effectively switches the LK screening off (thresholds ~1e-14 x the
!> production ones): the unscreened Fock builds of SO_HessVec_Fock for checks, of SO_FI_AO and
!> SO_Point_Ints (S-GEK micro points)
real(kind=wp), parameter :: Dmpk_NoScreen = 1.0e-14_wp
!> Point mode (SO_Orbitals_Point, the micro points of the S-GEK step, module SX_SGEK): only H, FI,
!> FA, AM, the energy and the columns JM(:,u,v,w) = (pu|vw) (u, v, w active) are formed; KM, GOp
!> and the other elements of JM are not. Every routine that would read them stops (Point_Guard)
logical(kind=iwp) :: Point_Mode = .false.
!> G^ql operators for the current densities: S(:,q) = sum_l GOp(:,:,q,l) X(:,l)
!> (all occupied q, l; compact mode: active q, l only, the other blocks are
!> applied from JM, KM directly, GContract_Compact)
real(kind=wp), allocatable :: GOp(:,:,:,:)
!> The effective (super-CI) model of SO-SCI (KKW-II, Eqs. 16 and 28-29): the
!> same quantities for E_eff = sum_pq (U^T F U)_pq D_pq with F = FI + FA fixed
!> and D the total 1-RDM (no two-electron terms); SO_Build_Eff. Its G
!> operators are 2 F (inactive q = l), F D_tu (active t, u) and zero otherwise,
!> so only F_E = F and the A matrix AM_E are stored (GContract_Eff)
real(kind=wp), allocatable :: AM_E(:,:), F_E(:,:)
!> The fixed reaction field of a previous run (RFpert) as SGFCIN used it in the current macro
!> iteration (SO_Keep_Fixed): H_Fixed = SGFCIN's one-electron Hamiltonian (OneHam plus the field;
!> AO, lower triangle per irrep, nTot1) and E_Fixed its shift of the constant energy (RF self
!> energy). Both are independent of the densities, so they hold at every orbital point of the
!> step. Get_OneHam and Set_Energies use them when allocated; freed by SO_Free_Fixed at the end
!> of RASSCF
real(kind=wp), allocatable :: H_Fixed(:)
real(kind=wp) :: E_Fixed = Zero

public :: nAct, nOrbT, SO_Build_Eff, SO_Dens_Diff, SO_Dense_Free, SO_Dense_Setup, SO_E2_Integrals, SO_E2_Orbital, SO_Energy, &
          SO_Energy_Dens, SO_Exp_Matrix, SO_Exp_Rotate, SO_FI_AO, SO_First_Order_H, SO_Free_Fixed, SO_GContract, SO_Gradient, &
          SO_Gradient_Dens, SO_Gradient_T, SO_Hess_Diag, SO_Hess_Diag_Eff, SO_HessVec, SO_HessVec_Fock, SO_HessVec_Mixed, &
          SO_HessVec_T, SO_Is_Rotation, SO_Keep_Fixed, SO_Memory_Need, SO_Model_Reason, SO_Orbitals, SO_Orbitals_Point, &
          SO_Pack_H2, SO_Point_Avail, SO_Point_Ints, SO_Rotate_Integrals, SO_Second_Order, SO_Set_Densities, SO_Sq_Densities, &
          SO_Supported, SO_SymGemm, SO_Unblock_D, SymOf, Typ, Typ_Act, Typ_Inact

contains

!> Whether (p,q) is a non-redundant orbital rotation (global orbital index):
!> the same irrep, different orbital types, neither of them frozen
function SO_Is_Rotation(p,q) result(Is_Rot)
  integer(kind=iwp), intent(in) :: p, q
  logical(kind=iwp) :: Is_Rot
  Is_Rot = (SymOf(p) == SymOf(q)) .and. (Typ(p) /= Typ(q)) .and. (Typ(p) /= Typ_Frozen) .and. (Typ(q) /= Typ_Frozen)
end function SO_Is_Rotation

!> Pair index in JM, KM, GOp of the occupied orbital q (global index): its
!> occupied index, or in the compact mode its active index (0 if q is not
!> active: its pairs are not stored)
function Slot(q) result(k)
  integer(kind=iwp), intent(in) :: q
  integer(kind=iwp) :: k
  if (Compact) then
    k = ActOf(q)
  else
    k = OccOf(q)
  end if
end function Slot

!> Orbital maps and the densities D (RASSCF's DMAT after the CI step:
!> packed, symmetry-blocked) and P (packed RASSCF 2-RDM, global index)
subroutine SO_Dense_Setup(D,P)
  real(kind=wp), intent(in) :: D(NACPAR), P(NACPR2)
  integer(kind=iwp) :: ig, iSym, r
  real(kind=wp), allocatable :: Dg(:)

  call SO_Dense_Free()
  call SO_Spaces()
  nOrbT = sum(nOrbSO(1:nSym))
  nSymB = nSym
  nOrbB(:) = 0
  nOrbB(1:nSym) = nOrbSO(1:nSym)
  iOffB(1) = 0
  do iSym=2,nSym
    iOffB(iSym) = iOffB(iSym-1)+nOrbB(iSym-1)
  end do
  nOcc = sum(nFro(1:nSym)+nIsh(1:nSym)+nAsh(1:nSym))
  nAct = sum(nAsh(1:nSym))
  call mma_allocate(Occ,nOcc,Label='Occ')
  call mma_allocate(Act,max(1,nAct),Label='Act')
  call mma_allocate(OccOf,nOrbT,Label='OccOf')
  call mma_allocate(ActOf,nOrbT,Label='ActOf')
  call mma_allocate(SymOf,nOrbT,Label='SymOf')
  call mma_allocate(Typ,nOrbT,Label='Typ')
  OccOf(:) = 0
  ActOf(:) = 0
  ig = 0
  nOcc = 0
  nAct = 0
  do iSym=1,nSym
    do r=1,nOrbSO(iSym)
      ig = ig+1
      SymOf(ig) = iSym
      if (r <= nFro(iSym)) then
        Typ(ig) = Typ_Frozen
      else if (r <= nFro(iSym)+nIsh(iSym)) then
        Typ(ig) = Typ_Inact
      else if (r <= nFro(iSym)+nIsh(iSym)+nAsh(iSym)) then
        Typ(ig) = Typ_Act
        nAct = nAct+1
        Act(nAct) = ig
        ActOf(ig) = nAct
      else
        Typ(ig) = Typ_Sec
      end if
      if (Typ(ig) <= Typ_Act) then
        nOcc = nOcc+1
        Occ(nOcc) = ig
        OccOf(ig) = nOcc
      end if
    end do
  end do

  ! D is RASSCF's DMAT after the CI step, symmetry-blocked (DBLOCK)
  call mma_allocate(Dg,max(1,nTri_Elem(nAct)),Label='Dg')
  call SO_Unblock_D(D,Dg)
  call SO_Set_Densities(Dg,P)
  call mma_deallocate(Dg)
end subroutine SO_Dense_Setup

!> Inverse of DBLOCK: the symmetry-blocked packed active 1-RDM Db (as
!> RASSCF keeps DMAT after the CI step) to the packed triangle Dg over
!> the global active index (as the solvers return it)
subroutine SO_Unblock_D(Db,Dg)
  real(kind=wp), intent(in) :: Db(NACPAR)
  real(kind=wp), intent(out) :: Dg(NACPAR)
  integer(kind=iwp) :: iA, iSym, iTU, nA, t, u
  nA = sum(nAsh(1:nSym))
  Dg(1:nTri_Elem(nA)) = Zero
  iA = 0
  iTU = 0
  do iSym=1,nSym
    do t=1,nAsh(iSym)
      do u=1,t
        iTU = iTU+1
        Dg(iTri(iA+t,iA+u)) = Db(iTU)
      end do
    end do
    iA = iA+nAsh(iSym)
  end do
end subroutine SO_Unblock_D

!> New densities D (packed triangle) and P (packed RASSCF 2-RDM); with
!> integrals present, FA, A and the energy are updated (no new integrals)
subroutine SO_Set_Densities(D,P)
  real(kind=wp), intent(in) :: D(NACPAR), P(NACPR2)
  integer(kind=iwp) :: ntu, nvx, t, u, v, x
  real(kind=wp) :: Fac

  if (.not. allocated(Dact)) then
    call mma_allocate(Dact,max(1,nAct),max(1,nAct),Label='Dact')
    call mma_allocate(Gam,max(1,nAct),max(1,nAct),max(1,nAct),max(1,nAct),Label='Gam')
  end if
  Dact(:,:) = Zero
  Gam(:,:,:,:) = Zero
  do t=1,nAct
    do u=1,nAct
      Dact(t,u) = D(iTri(t,u))
    end do
  end do
  ! the RASSCF packing of the 2-RDM (see PMAT_RASSCF): with tu = (t,u),
  ! vx = (v,x), p = P((tu,vx)), the element used against (tu|vx) for
  ! v>=x is X = Fac*p (Fac = 2, or for tu < vx: 4 if t=u, v/=x; 1 if
  ! t/=u, v=x); G_tu,vx = X/2 for v/=x, X for v=x.
  do t=1,nAct
    do u=1,nAct
      ntu = iTri(t,u)
      do v=1,nAct
        do x=1,nAct
          nvx = iTri(v,x)
          Fac = Two
          if (ntu < nvx) then
            if ((t == u) .and. (v /= x)) then
              Fac = Four
            else if ((t /= u) .and. (v == x)) then
              Fac = One
            end if
          end if
          if (v /= x) Fac = Half*Fac
          Gam(t,u,v,x) = Fac*P(iTri(ntu,nvx))
        end do
      end do
    end do
  end do
  if (allocated(JM)) call SO_Derived()
end subroutine SO_Set_Densities

!> Integrals for the orbitals CMO, then FI, FA, A and the energy (fixed densities)
subroutine SO_Orbitals(CMO,FI_AO)
  real(kind=wp), intent(in) :: CMO(nTot2)
  !> optional: the inactive Fock matrix of RASSCF (AO, triangular per irrep, as
  !> after TRACTL2). Then the compact mode: only J^tu, K^tu of the active pairs
  !> are formed and stored, FI is taken from FI_AO. Enough for the gradient, FA,
  !> A and the exact Hessian between active rotations (SO_HessVec_Mixed,
  !> SO_Hess_Diag), not for WMK.
  real(kind=wp), intent(in), optional :: FI_AO(nTot1)
  integer(kind=iwp) :: i, iOff(8), iSym, kg, nSlot
  logical(kind=iwp) :: Use_JK2
  real(kind=wp), allocatable :: HAO(:), Res(:)

  iOff(1) = 0
  do iSym=2,nSym
    iOff(iSym) = iOff(iSym-1)+nOrbSO(iSym-1)
  end do
  call Free_Integrals()
  call mma_deallocate(AM_E,safe='*')
  call mma_deallocate(F_E,safe='*')
  Point_Mode = .false.
  Compact = present(FI_AO)
  nSlot = merge(nAct,nOcc,Compact)
  call mma_allocate(JM,nOrbT,nOrbT,nSlot,nSlot,Label='SO_JM')
  call mma_allocate(KM,nOrbT,nOrbT,nSlot,nSlot,Label='SO_KM')
  call mma_allocate(H,nOrbT,nOrbT,Label='SO_H')
  call mma_allocate(FI,nOrbT,nOrbT,Label='SO_FI')
  call mma_allocate(FA,nOrbT,nOrbT,Label='SO_FA')
  call mma_allocate(AM,nOrbT,nOrbT,Label='SO_AM')
  call mma_allocate(CMO_Cur,nTot2,Label='SO_CMO')
  CMO_Cur(:) = CMO(:)
  JM(:,:,:,:) = Zero
  KM(:,:,:,:) = Zero

  ! compact mode with Cholesky/RI: J^tu, K^tu of the active pairs from Fock_Build (Ext_IntJK2,
  ! JK2_Pairs_All), no MO transformation. Otherwise the transform.
  Use_JK2 = .false.
  if (Compact) then
    call SO_JK2_Res(CMO,Res,Use_JK2)
    if (Use_JK2) then
      call SO_JK2_Fill(Res,iOff)
      call mma_deallocate(Res)
    end if
  end if
  if (.not. Use_JK2) call SO_Transformed_JK()

  ! one-electron Hamiltonian in the MO basis
  call mma_allocate(HAO,nTot1+4,Label='HAO')
  call Get_OneHam(HAO)
  call To_MO(CMO,HAO,H)
  call mma_deallocate(HAO)

  if (Compact) then
    ! FI of RASSCF (the integrals of the inactive pairs are not formed)
    call To_MO(CMO,FI_AO,FI)
  else
    ! FI = h + sum_i (2 J^ii - K^ii)
    FI(:,:) = H(:,:)
    do kg=1,nOcc
      i = Occ(kg)
      if (Typ(i) <= Typ_Inact) FI(:,:) = FI(:,:)+Two*JM(:,:,kg,kg)-KM(:,:,kg,kg)
    end do
  end if
  call SO_Derived()

  contains

  !> J^kl, K^kl of the occupied (compact: active) pairs from the MO transformation (SO_Integrals)
  subroutine SO_Transformed_JK()
    integer(kind=iwp) :: iSymK, iSymL, iSymR, iSymS, k, kg, ks, l, lg, ls, MaxOrb, nR, s
    real(kind=wp), allocatable :: Blk(:)
    call SO_Transform(CMO)
    MaxOrb = max(1,maxval(nOrbSO(1:nSym)))
    ! one irrep block (r,s), contiguous: SO_Get_J/K take it as explicit-shape (nR,nS)
    call mma_allocate(Blk,MaxOrb**2,Label='Blk')
    do kg=1,nOcc
      k = Occ(kg)
      iSymK = SymOf(k)
      do lg=1,nOcc
        l = Occ(lg)
        iSymL = SymOf(l)
        ks = Slot(k)
        ls = Slot(l)
        if (ks*ls == 0) cycle
        do iSymR=1,nSym
          ! J^kl_rs = (rs|kl): Sym(r) x Sym(s) = Sym(k) x Sym(l)
          iSymS = Mul(Mul(iSymK,iSymL),iSymR)
          if ((nOrbSO(iSymR) > 0) .and. (nOrbSO(iSymS) > 0)) then
            call SO_Get_J(iSymR,iSymS,iSymK,iSymL,k-iOff(iSymK),l-iOff(iSymL),Blk)
            nR = nOrbSO(iSymR)
            do s=1,nOrbSO(iSymS)
              JM(iOff(iSymR)+1:iOff(iSymR)+nR,iOff(iSymS)+s,ks,ls) = Blk((s-1)*nR+1:s*nR)
            end do
          end if
          ! K^kl_rs = (rk|sl): Sym(r) x Sym(k) = Sym(s) x Sym(l)
          iSymS = Mul(Mul(iSymR,iSymK),iSymL)
          if ((nOrbSO(iSymR) > 0) .and. (nOrbSO(iSymS) > 0)) then
            call SO_Get_K(iSymR,iSymS,iSymK,iSymL,k-iOff(iSymK),l-iOff(iSymL),Blk)
            nR = nOrbSO(iSymR)
            do s=1,nOrbSO(iSymS)
              KM(iOff(iSymR)+1:iOff(iSymR)+nR,iOff(iSymS)+s,ks,ls) = Blk((s-1)*nR+1:s*nR)
            end do
          end if
        end do
      end do
    end do
    call mma_deallocate(Blk)
    call SO_Integrals_Free()
  end subroutine SO_Transformed_JK

end subroutine SO_Orbitals

!> M = C^T A C per irrep for the orbitals C (CMO, all orbitals of SO_Spaces) and the AO matrix A
!> (triangular per irrep, nTot1); M in the global orbital index
subroutine To_MO(C,A,M)
  real(kind=wp), intent(in) :: C(nTot2), A(nTot1)
  real(kind=wp), intent(out) :: M(nOrbT,nOrbT)
  integer(kind=iwp) :: iC, iS, iT, nB, nO
  real(kind=wp), allocatable :: Sq(:,:), Tmp(:,:)
  M(:,:) = Zero
  iT = 0
  iC = 0
  do iS=1,nSym
    nB = nBas(iS)
    nO = nOrbSO(iS)
    if (nO > 0) then
      call mma_allocate(Sq,nB,nB,Label='Sq')
      call mma_allocate(Tmp,nB,nO,Label='Tmp')
      call Square(A(iT+1),Sq,1,nB,nB)
      call DGEMM_('N','N',nB,nO,nB,One,Sq,nB,C(iC+1),nB,Zero,Tmp,nB)
      call DGEMM_('T','N',nO,nO,nB,One,C(iC+1),nB,Tmp,nB,Zero,M(iOffB(iS)+1,iOffB(iS)+1),nOrbT)
      call mma_deallocate(Sq)
      call mma_deallocate(Tmp)
    end if
    iT = iT+nTri_Elem(nB)
    iC = iC+nB**2
  end do
end subroutine To_MO

!> J^tu_pq = (pq|tu) and K^tu_pq = (pt|qu) of all active pairs t <= u (also sym(t) /= sym(u)) for
!> the orbitals CMO, from one Fock_Build call (Ext_IntJK2, JK2_Pairs_All; Cholesky/RI only).
!> Res: the result of the extra (layout: Cho_JK2 module header; read by SO_JK2_Fill), allocated
!> here when Ok. Ok = .false. without Cholesky/RI, when the extra cannot be formed (memory) or
!> when Fock_Build fails; the caller then uses the MO transformation.
subroutine SO_JK2_Res(CMO,Res,Ok)
  real(kind=wp), intent(in) :: CMO(nTot2)
  real(kind=wp), allocatable, target, intent(out) :: Res(:)
  logical(kind=iwp), intent(out) :: Ok
  integer(kind=iwp) :: iC, iS, n, nA(8), p, rc, t
  real(kind=wp) :: cJ(1,1), cK(1,1)
  logical(kind=iwp) :: Use_Cho
  type(DSBA_Type), target :: AC, DZ, FZ(1), PC
  type(Fock_Dens) :: FD(1)
  type(Fock_Extra) :: Ext(1)

  Ok = .false.
  call DecideOnCholesky(Use_Cho)
  if (.not. Use_Cho) return
  nA(:) = 0
  nA(1:nSym) = nAsh(1:nSym)
  ! P = all orbitals 1..nOrbSO, A = the active orbitals (rows), a zero density: only the extra
  call Allocate_DT(PC,nBas,nOrbSO,nSym)
  call Allocate_DT(AC,nA,nBas,nSym)
  call Allocate_DT(DZ,nBas,nBas,nSym,aCase='TRI')
  call Allocate_DT(FZ(1),nBas,nBas,nSym,aCase='TRI')
  iC = 0
  do iS=1,nSym
    do p=1,nOrbSO(iS)
      PC%SB(iS)%A2(:,p) = CMO(iC+(p-1)*nBas(iS)+1:iC+p*nBas(iS))
    end do
    do t=1,nA(iS)
      AC%SB(iS)%A2(t,:) = CMO(iC+(nFro(iS)+nIsh(iS)+t-1)*nBas(iS)+1:iC+(nFro(iS)+nIsh(iS)+t)*nBas(iS))
    end do
    DZ%SB(iS)%A1(:) = Zero
    FZ(1)%SB(iS)%A1(:) = Zero
    iC = iC+nBas(iS)**2
  end do
  call Fock_Dens_Set(FD(1),1,nBas,rc,DAO=DZ)
  cJ(:,:) = Zero
  cK(:,:) = Zero
  Ext(1)%Kind = Ext_IntJK2
  Ext(1)%P => PC
  Ext(1)%A => AC
  Ext(1)%nP(1:nSym) = nOrbSO(1:nSym)
  Ext(1)%nA(:) = nA(:)
  Ext(1)%Pairs = JK2_Pairs_All
  n = Fock_Extra_Size(Ext(1))
  if ((n >= 0) .and. (rc == Fock_OK)) then
    call mma_allocate(Res,n,Label='JK2Res')
    Ext(1)%Res => Res
    call Fock_Build(rc,FD,FZ,cJ,cK,Fock_Opt(Backend=Fock_ChoLK),Ext)
    Ok = (rc == Fock_OK)
    if (.not. Ok) call mma_deallocate(Res)
  end if
  call Deallocate_DT(PC)
  call Deallocate_DT(AC)
  call Deallocate_DT(DZ)
  call Deallocate_DT(FZ(1))
end subroutine SO_JK2_Res

!> HR = exact Hessian times R (as SO_HessVec) in the compact mode, for all rotations: the
!> blocks between two active-index orbitals from GOp (G^tu), the blocks that need the integrals
!> of inactive pairs from two Fock builds of one-index-transformed densities (SO_Fock_Tilde).
!> With L^kl_ps = 4 K^kl_ps - K^kl_sp - J^kl_ps (Eq. 13, KKW-I) and X = R:
!>   sum_j L^ij X(:,j) = F~I(:,i),   sum_j L^vj X(:,j) = F~I(:,v),   sum_t G^jt X(:,t) = F~A(:,j),
!>   F~I = (2J-K)[D_I + D_I^T], D_I = sum_j (C X)_j C_j^T  (j inactive),
!>   F~A = (2J-K)[D_A + D_A^T], D_A = sum_v (C X D)_v C_v^T (v active, D the active 1-RDM),
!> so S(:,q) = sum_l G^ql X(:,l) is
!>   S(:,i) = sum_u G^iu X(:,u) [F~A(:,i)] + 2 F X(:,i) + 2 F~I(:,i)        (i inactive)
!>   S(:,t) = sum_u G^tu X(:,u) + sum_v D_tv F~I(:,v)                       (t active)
!> with F = FI + FA, and HR = Y - Y^T, Y = A R^T + R^T A + 2 S. S(:,f) of frozen f enters only
!> redundant elements and is left zero. Exact: Screen = .false. (no LK screening, checks only)
subroutine SO_HessVec_Fock(R,HR,Screen)
  real(kind=wp), intent(in) :: R(nOrbT,nOrbT)
  real(kind=wp), intent(out) :: HR(nOrbT,nOrbT)
  logical(kind=iwp), intent(in), optional :: Screen
  integer(kind=iwp) :: i, iq, kg, oq, t, v
  logical(kind=iwp) :: Scr
  real(kind=wp), allocatable :: FT(:,:,:), S(:,:), Y(:,:)

  if (.not. Compact) call SysAbendMsg('SO_HessVec_Fock','needs the compact mode','(SO_Orbitals with FI)')
  call Point_Guard('SO_HessVec_Fock')
  Scr = .true.
  if (present(Screen)) Scr = Screen
  call mma_allocate(FT,nOrbT,nOrbT,2,Label='SO_FT')
  call mma_allocate(S,nOrbT,nOrbT,Label='SO_S')
  call mma_allocate(Y,nOrbT,nOrbT,Label='SO_Y')
  call SO_Fock_Tilde(R,Scr,FT)
  ! G^tu (both active): all rows
  call GContract_With(nAct,Act,R,S)
  Y(:,:) = FI(:,:)+FA(:,:)
  do kg=1,nOcc
    i = Occ(kg)
    if (Typ(i) /= Typ_Inact) cycle
    iq = SymOf(i)
    oq = iOffB(iq)
    call DGEMV_('N',nOrbB(iq),nOrbB(iq),Two,Y(oq+1,oq+1),nOrbT,R(oq+1,i),1,One,S(oq+1,i),1)
    S(:,i) = S(:,i)+Two*FT(:,i,1)+FT(:,i,2)
  end do
  do t=1,nAct
    do v=1,nAct
      if (Dact(t,v) /= Zero) S(:,Act(t)) = S(:,Act(t))+Dact(t,v)*FT(:,Act(v),1)
    end do
  end do
  Y(:,:) = Two*S(:,:)
  call SO_SymGemm('BB','N','T',One,AM,R,One,Y)
  call SO_SymGemm('BB','T','N',One,R,AM,One,Y)
  HR(:,:) = Y(:,:)-transpose(Y(:,:))
  call mma_deallocate(FT)
  call mma_deallocate(S)
  call mma_deallocate(Y)
end subroutine SO_HessVec_Fock

!> FI of the orbitals CMO in the AO basis (lower triangle per irrep, the layout of RASSCF's FI after TRACTL2):
!> FI = h + J[D_I] - 1/2 K[D_I], D_I = 2 sum_i C_i C_i^T over the frozen and inactive orbitals of CMO.
!> The integrals the run has decide the route (DecideOnCholesky): Cholesky/RI: one Fock_Build_JK call (LK backend
!> without screening: the energies and gradients of the S-GEK micro loop, module SX_SGEK, need exact data);
!> conventional: FTwo_Drv (FOCKTWO on the two-electron integral file, as FA_Refresh and CASPT2's frozen Fock).
!> FTwo_Drv gets D_I as the folded triangle (DI%A0: off-diagonal elements doubled, diagonal as is) and as square
!> matrices (DSq), and adds the two-electron part to what F(1) holds (zero here).
!> Parallel runs: Fock_Build does not sum F over the processes (each holds its share of the Cholesky vectors):
!> GADgop of the two-electron part, as FA_Refresh. FTwo_Drv returns the full F on every process (replicated work
!> on the integral file, as RASSCF's own conventional Fock matrices): no sum.
subroutine SO_FI_AO(CMO,FIAO)
  real(kind=wp), intent(in) :: CMO(nTot2)
  real(kind=wp), intent(out) :: FIAO(nTot1)
  integer(kind=iwp) :: iC, iS, Keep(8), nb, nc(8), rc
  logical(kind=iwp) :: Use_Cho
  type(DSBA_Type), target :: DI, XI
  type(DSBA_Type) :: F(1)
  real(kind=wp), allocatable :: DSq(:)

  nc(:) = 0
  nc(1:nSym) = nFro(1:nSym)+nIsh(1:nSym)
  call Allocate_DT(XI,nBas,nc,nSym)
  call Allocate_DT(DI,nBas,nBas,nSym,aCase='TRI')
  call Allocate_DT(F(1),nBas,nBas,nSym,aCase='TRI')
  call Inactive_Density(CMO,nc,XI,DI)
  F(1)%A0(:) = Zero
  call DecideOnCholesky(Use_Cho)
  ! the LK backend must never see a run without Cholesky/RI vectors
  if (Use_Cho .neqv. DoCholesky) call SysAbendMsg('SO_FI_AO','Cholesky/RI flags of the run disagree','')
  if ((sum(nc) > 0) .and. Use_Cho) then
    call Fock_Build_JK(rc,F,nBas,DI,XI,nc,-Half, &
                       Fock_Opt(Backend=Fock_ChoLK,nScreen=nScreen,dmpk=Dmpk_NoScreen,dFmat=abs(CBLBM),LKExactBound=.false.))
    if (rc /= Fock_OK) call SysAbendMsg('SO_FI_AO','Fock_Build failed','')
#   ifdef _MOLCAS_MPP_
    if ((nProcs > 1) .and. Is_Real_Par()) call GADgop(F(1)%A0,nTot1,'+')
#   endif
  else if (sum(nc) > 0) then
    ! FTwo_Drv: D_I folded (DI, off-diagonal doubled) and square (DSq); F accumulated
    call mma_allocate(DSq,nTot2,Label='SO_DSq')
    iC = 0
    do iS=1,nSym
      nb = nBas(iS)
      if (nb*nc(iS) > 0) then
        call DGEMM_('N','T',nb,nb,nc(iS),One,XI%SB(iS)%A2,nb,XI%SB(iS)%A2,nb,Zero,DSq(iC+1),nb)
      else
        DSq(iC+1:iC+nb**2) = Zero
      end if
      iC = iC+nb**2
    end do
    Keep(:) = 0
    call FTwo_Drv(nSym,nBas,nc,Keep,DI%A0,DSq,F(1)%A0,nTot1,One,maxval(nBas(1:nSym)),CMO)
    call mma_deallocate(DSq)
  end if
  call Add_OneHam(F(1)%A0,FIAO)
  call Deallocate_DT(XI)
  call Deallocate_DT(DI)
  call Deallocate_DT(F(1))
end subroutine SO_FI_AO

!> XI = sqrt(2) C_k (k = 1..nc(iS) per irrep, the first nc orbitals of CMO) and DI = XI XI^T = D_I
!> folded (lower triangle per irrep, off-diagonal elements doubled); XI, DI allocated by the caller
subroutine Inactive_Density(CMO,nc,XI,DI)
  real(kind=wp), intent(in) :: CMO(nTot2)
  integer(kind=iwp), intent(in) :: nc(8)
  type(DSBA_Type), intent(inout) :: XI, DI
  integer(kind=iwp) :: i, iC, ij, iS, j, k, nb
  iC = 0
  do iS=1,nSym
    nb = nBas(iS)
    do k=1,nc(iS)
      XI%SB(iS)%A2(:,k) = sqrt(Two)*CMO(iC+(k-1)*nb+1:iC+k*nb)
    end do
    ij = 0
    do i=1,nb
      do j=1,i
        ij = ij+1
        DI%SB(iS)%A1(ij) = Zero
        do k=1,nc(iS)
          DI%SB(iS)%A1(ij) = DI%SB(iS)%A1(ij)+XI%SB(iS)%A2(i,k)*XI%SB(iS)%A2(j,k)
        end do
        if (i /= j) DI%SB(iS)%A1(ij) = Two*DI%SB(iS)%A1(ij)
      end do
    end do
    iC = iC+nb**2
  end do
end subroutine Inactive_Density

!> FIAO = h + F2 (AO, lower triangle per irrep, nTot1), h the one-electron Hamiltonian (OneHam)
subroutine Add_OneHam(F2,FIAO)
  real(kind=wp), intent(in) :: F2(nTot1)
  real(kind=wp), intent(out) :: FIAO(nTot1)
  real(kind=wp), allocatable :: HAO(:)
  call mma_allocate(HAO,nTot1+4,Label='HAO')
  call Get_OneHam(HAO)
  FIAO(:) = HAO(1:nTot1)+F2(:)
  call mma_deallocate(HAO)
end subroutine Add_OneHam

!> The one-electron Hamiltonian (AO, lower triangle per irrep; HAO of size nTot1+4 for RdOne)
subroutine Get_OneHam(HAO)
  real(kind=wp), intent(out) :: HAO(nTot1+4)
  integer(kind=iwp) :: iComp, iOpt, iRc, iSyLbl
  character(len=8) :: Label
  ! the one-electron Hamiltonian of SGFCIN with its fixed terms (SO_Keep_Fixed)
  if (allocated(H_Fixed)) then
    HAO(1:nTot1) = H_Fixed(:)
    HAO(nTot1+1:) = Zero
    return
  end if
  iRc = -1
  Label = 'OneHam'
  ! RdOne may write to its option, component and symmetry arguments: variables
  iOpt = ibset(ibset(0,sNoOri),sNoNuc)
  iComp = 1
  iSyLbl = 1
  call RdOne(iRc,iOpt,Label,iComp,HAO,iSyLbl)
  if (iRc /= 0) call SysAbendMsg('SO_Dense','Error reading OneHam','')
end subroutine Get_OneHam

!> Keep the one-electron Hamiltonian H1 (AO, lower triangle per irrep) and the constant-energy shift
!> Shift that SGFCIN used in this iteration with a fixed reaction field (RFpert): the model of the
!> S-GEK step then uses them instead of OneHam and PotNuc (module variables H_Fixed, E_Fixed)
subroutine SO_Keep_Fixed(H1,Shift)
  real(kind=wp), intent(in) :: H1(nTot1), Shift
  if (.not. allocated(H_Fixed)) call mma_allocate(H_Fixed,nTot1,Label='SO_HFixed')
  H_Fixed(:) = H1(:)
  E_Fixed = Shift
end subroutine SO_Keep_Fixed

!> Free the fixed terms of SO_Keep_Fixed (end of RASSCF)
subroutine SO_Free_Fixed()
  call mma_deallocate(H_Fixed,safe='*')
  E_Fixed = Zero
end subroutine SO_Free_Fixed

!> Whether SO_Point_Ints can be used: the run has Cholesky/RI vectors (the LK backend)
function SO_Point_Avail() result(Avail)
  logical(kind=iwp) :: Avail
  call DecideOnCholesky(Avail)
end function SO_Point_Avail

!> The integrals of one S-GEK micro point for the orbitals CMO (Cholesky/RI only), from ONE
!> Fock_Build (LK backend without screening: dmpk = Dmpk_NoScreen and the threshold floor, dF_NoScreen;
!> the pattern of CHO_CAS_DRV's LK branch) with two densities and the extra Ext_IntPWXY:
!>   FIAO = h + J[D_I] - 1/2 K[D_I],  D_I = 2 sum_i C_i C_i^T (frozen + inactive), X = sqrt(2) C_I
!>   FAAO = J[D_A] - 1/2 K[D_A],      D_A = sum_tu C_t D_tu C_u^T (active, D the fixed 1-RDM),
!>          X = C_A V w^(1/2) per irrep from the eigen-decomposition D = V diag(w) V^T of the irrep
!>          block of the 1-RDM (Active_Factor): exact to round-off (an AO-basis pivoted Cholesky
!>          factor, CD_InCore as in CHO_CAS_DRV, reproduced D_A only to ~1e-10: sec. 95 of the S-GEK
!>          notes)
!>   PWXY = (pw|xy), p = all orbitals of SO_Spaces (frozen included, the rows of JM), w, x, y
!>          active, in the layout of module Cho_PWXY (GET_TUVX); allocated here
!> (AO matrices lower triangle per irrep, nTot1). Without frozen and inactive orbitals only D_A.
!> Parallel runs: Fock_Build sums neither F nor the PWXY result over the processes: GADgop of all
!> three here (as TRACTL2 after CHO_CAS_DRV); every process forms the same D_A factor (the same Dact and
!> the same LAPACK call).
subroutine SO_Point_Ints(CMO,FIAO,FAAO,PWXY)
  real(kind=wp), intent(in) :: CMO(nTot2)
  real(kind=wp), intent(out) :: FIAO(nTot1), FAAO(nTot1)
  real(kind=wp), allocatable, target, intent(out) :: PWXY(:)
  integer(kind=iwp) :: i, iA0, iC, ij, iS, j, n, nA(8), nb, nc(8), nD, nXA(8), p, rc, t
  real(kind=wp) :: cJ(2,2), cK(2,2)
  type(DSBA_Type), target :: AC, DA, DI, PC, XA, XI
  type(DSBA_Type) :: F(2)
  type(Fock_Dens) :: FD(2)
  type(Fock_Extra) :: Ext(1)
  real(kind=wp), allocatable :: DSq(:,:), Tmp(:,:)
  ! dF_NoScreen: the LK threshold Cho_LK_ScreeningThreshold(dFmat) = max(min(ThrCom,1e-6) dFmat, 1e-15) for
  ! 0 <= dFmat <= 1: dFmat = 0 gives its floor 1e-15, independent of the convergence level (CBLBM), so all
  ! points of all macro iterations lie on one unscreened surface
  real(kind=wp), parameter :: dF_NoScreen = Zero

  if (.not. SO_Point_Avail()) call SysAbendMsg('SO_Point_Ints','needs Cholesky/RI vectors','')
  nc(:) = 0
  nA(:) = 0
  nXA(:) = 0
  nc(1:nSym) = nFro(1:nSym)+nIsh(1:nSym)
  nA(1:nSym) = nAsh(1:nSym)
  call Allocate_DT(XI,nBas,nc,nSym)
  call Allocate_DT(DI,nBas,nBas,nSym,aCase='TRI')
  call Allocate_DT(DA,nBas,nBas,nSym,aCase='TRI')
  call Allocate_DT(XA,nBas,nA,nSym)
  call Allocate_DT(F(1),nBas,nBas,nSym,aCase='TRI')
  call Allocate_DT(F(2),nBas,nBas,nSym,aCase='TRI')
  call Allocate_DT(PC,nBas,nOrbSO,nSym)
  call Allocate_DT(AC,nA,nBas,nSym)
  call Inactive_Density(CMO,nc,XI,DI)
  F(1)%A0(:) = Zero
  F(2)%A0(:) = Zero
  DA%A0(:) = Zero
  iC = 0
  iA0 = 0
  do iS=1,nSym
    nb = nBas(iS)
    do p=1,nOrbSO(iS)
      PC%SB(iS)%A2(:,p) = CMO(iC+(p-1)*nb+1:iC+p*nb)
    end do
    do t=1,nA(iS)
      AC%SB(iS)%A2(t,:) = CMO(iC+(nc(iS)+t-1)*nb+1:iC+(nc(iS)+t)*nb)
    end do
    if (nA(iS)*nb > 0) then
      ! D_A of the irrep (square), folded into DA (for J); its factor XA (for the LK exchange)
      call mma_allocate(Tmp,nb,nA(iS),Label='SO_DTmp')
      call mma_allocate(DSq,nb,nb,Label='SO_DSq')
      call DGEMM_('N','N',nb,nA(iS),nA(iS),One,CMO(iC+nc(iS)*nb+1),nb,Dact(iA0+1,iA0+1),size(Dact,1,kind=iwp),Zero,Tmp,nb)
      call DGEMM_('N','T',nb,nb,nA(iS),One,Tmp,nb,CMO(iC+nc(iS)*nb+1),nb,Zero,DSq,nb)
      ij = 0
      do i=1,nb
        do j=1,i
          ij = ij+1
          DA%SB(iS)%A1(ij) = DSq(i,j)
          if (i /= j) DA%SB(iS)%A1(ij) = DSq(i,j)+DSq(j,i)
        end do
      end do
      call Active_Factor(nb,nA(iS),iA0,CMO(iC+nc(iS)*nb+1),XA%SB(iS)%A2,nXA(iS))
      call mma_deallocate(Tmp)
      call mma_deallocate(DSq)
    end if
    iC = iC+nb**2
    iA0 = iA0+nA(iS)
  end do
  ! densities: [D_I,] D_A -> outputs F(3-nD:2)
  nD = 0
  rc = Fock_OK
  if (sum(nc) > 0) then
    nD = 1
    call Fock_Dens_Set(FD(1),1,nBas,rc,DAO=DI,X=XI,nX=nc)
  end if
  if (rc == Fock_OK) then
    nD = nD+1
    call Fock_Dens_Set(FD(nD),1,nBas,rc,DAO=DA,X=XA,nX=nXA)
  end if
  if (rc /= Fock_OK) call SysAbendMsg('SO_Point_Ints','Fock_Dens_Set failed','')
  cJ(:,:) = Zero
  cK(:,:) = Zero
  do i=1,nD
    cJ(i,i) = One
    cK(i,i) = -Half
  end do
  Ext(1)%Kind = Ext_IntPWXY
  Ext(1)%P => PC
  Ext(1)%A => AC
  Ext(1)%nP(:) = 0
  Ext(1)%nP(1:nSym) = nOrbSO(1:nSym)
  Ext(1)%nA(:) = nA(:)
  n = Fock_Extra_Size(Ext(1))
  if (n < 0) call SysAbendMsg('SO_Point_Ints','unknown size of the (pw|xy) extra','')
  call mma_allocate(PWXY,n,Label='SO_PWXY')
  PWXY(:) = Zero
  Ext(1)%Res => PWXY
  call Fock_Build(rc,FD(1:nD),F(3-nD:2),cJ(1:nD,1:nD),cK(1:nD,1:nD), &
                  Fock_Opt(Backend=Fock_ChoLK,nScreen=nScreen,dmpk=Dmpk_NoScreen,dFmat=dF_NoScreen,LKExactBound=.false.),Ext)
  if (rc /= Fock_OK) call SysAbendMsg('SO_Point_Ints','Fock_Build failed','')
# ifdef _MOLCAS_MPP_
  if ((nProcs > 1) .and. Is_Real_Par()) then
    call GADgop(F(1)%A0,nTot1,'+')
    call GADgop(F(2)%A0,nTot1,'+')
    call GADgop(PWXY,n,'+')
  end if
# endif
  call Add_OneHam(F(1)%A0,FIAO)
  FAAO(:) = F(2)%A0(:)
  call Deallocate_DT(XI)
  call Deallocate_DT(DI)
  call Deallocate_DT(DA)
  call Deallocate_DT(XA)
  call Deallocate_DT(F(1))
  call Deallocate_DT(F(2))
  call Deallocate_DT(PC)
  call Deallocate_DT(AC)
end subroutine SO_Point_Ints

!> X(:,1:NumV) = C_A V w^(1/2) with D = V diag(w) V^T (dsyev), D = Dact(iA0+1:iA0+nA,iA0+1:iA0+nA) the block of
!> the active 1-RDM of one irrep and C_A (nb x nA) its active orbitals, so that X X^T = C_A D C_A^T = D_A;
!> eigenvalues w <= Thr_W max(w) (zero occupations, round-off; D is positive semidefinite) are left out
!> (NumV <= nA)
subroutine Active_Factor(nb,nA,iA0,CA,X,NumV)
  integer(kind=iwp), intent(in) :: nb, nA, iA0
  real(kind=wp), intent(in) :: CA(nb,nA)
  real(kind=wp), intent(out) :: X(nb,nA)
  integer(kind=iwp), intent(out) :: NumV
  integer(kind=iwp) :: Info, k, lWrk
  real(kind=wp) :: WMax, WQ(1)
  real(kind=wp), allocatable :: V(:,:), W(:), Wrk(:)
  real(kind=wp), parameter :: Thr_W = 1.0e-12_wp
  call mma_allocate(V,nA,nA,Label='SO_FacV')
  call mma_allocate(W,nA,Label='SO_FacW')
  V(:,:) = Dact(iA0+1:iA0+nA,iA0+1:iA0+nA)
  call dsyev_('V','L',nA,V,nA,W,WQ,-1,Info)
  lWrk = max(1,int(WQ(1),kind=iwp))
  call mma_allocate(Wrk,lWrk,Label='SO_FacWrk')
  call dsyev_('V','L',nA,V,nA,W,Wrk,lWrk,Info)
  if (Info /= 0) call SysAbendMsg('Active_Factor','eigen-decomposition of the active density failed','')
  WMax = maxval(W)
  NumV = 0
  do k=1,nA
    if (W(k) > Thr_W*WMax) then
      NumV = NumV+1
      V(:,NumV) = V(:,k)*sqrt(W(k))
    end if
  end do
  X(:,:) = Zero
  if (NumV > 0) call DGEMM_('N','N',nb,NumV,nA,One,CA,nb,V,nA,Zero,X,nb)
  call mma_deallocate(V)
  call mma_deallocate(W)
  call mma_deallocate(Wrk)
end subroutine Active_Factor

!> The point mode of SO_Orbitals (S-GEK micro points): from the integrals of SO_Point_Ints for the
!> same orbitals CMO: H, FI (FIAO), FA (FAAO), the columns JM(:,u,v,w) = (pu|vw) (u, v, w active)
!> from PWXY, AM (A_From_FA) and the energies. KM, GOp and the other elements of JM are not formed
!> (Point_Mode: the routines that need them stop). Enough for SO_Energy and SO_Gradient.
subroutine SO_Orbitals_Point(CMO,FIAO,FAAO,PWXY)
  real(kind=wp), intent(in) :: CMO(nTot2), FIAO(nTot1), FAAO(nTot1), PWXY(:)
  integer(kind=iwp) :: iR, iSp, iSu, iSv, iSx, nP, p0, u, ug, v, vs, x, xm, xs
  real(kind=wp), allocatable :: HAO(:)

  call Free_Integrals()
  call mma_deallocate(AM_E,safe='*')
  call mma_deallocate(F_E,safe='*')
  Compact = .true.
  Point_Mode = .true.
  call mma_allocate(JM,nOrbT,nOrbT,nAct,nAct,Label='SO_JM')
  call mma_allocate(H,nOrbT,nOrbT,Label='SO_H')
  call mma_allocate(FI,nOrbT,nOrbT,Label='SO_FI')
  call mma_allocate(FA,nOrbT,nOrbT,Label='SO_FA')
  call mma_allocate(AM,nOrbT,nOrbT,Label='SO_AM')
  call mma_allocate(CMO_Cur,nTot2,Label='SO_CMO')
  CMO_Cur(:) = CMO(:)
  JM(:,:,:,:) = Zero
  call mma_allocate(HAO,nTot1+4,Label='HAO')
  call Get_OneHam(HAO)
  call To_MO(CMO,HAO,H)
  call mma_deallocate(HAO)
  call To_MO(CMO,FIAO,FI)
  call To_MO(CMO,FAAO,FA)
  ! (pu|vx) = J^vx(p,u) = J^xv(p,u); PWXY walked in the order of its layout (module Cho_PWXY,
  ! GET_TUVX): sym(p), sym(u), sym(x) <= sym(v), then v, x (x <= v if the irreps are equal), u, p
  iR = 0
  do iSp=1,nSym
    nP = nOrbSO(iSp)
    p0 = iOffB(iSp)
    do iSu=1,nSym
      do iSv=1,nSym
        iSx = Mul(Mul(iSp,iSu),iSv)
        if (iSx > iSv) cycle
        do v=1,nAsh(iSv)
          vs = ActOf(iOffB(iSv)+nFro(iSv)+nIsh(iSv)+v)
          xm = nAsh(iSx)
          if (iSx == iSv) xm = v
          do x=1,xm
            xs = ActOf(iOffB(iSx)+nFro(iSx)+nIsh(iSx)+x)
            do u=1,nAsh(iSu)
              ug = iOffB(iSu)+nFro(iSu)+nIsh(iSu)+u
              JM(p0+1:p0+nP,ug,vs,xs) = PWXY(iR+1:iR+nP)
              JM(p0+1:p0+nP,ug,xs,vs) = PWXY(iR+1:iR+nP)
              iR = iR+nP
            end do
          end do
        end do
      end do
    end do
  end do
  if (iR /= size(PWXY,kind=iwp)) call SysAbendMsg('SO_Orbitals_Point','(pw|xy) layout mismatch','')
  call A_From_FA(Dact,Gam,One,FA,AM)
  call Set_Energies()
end subroutine SO_Orbitals_Point

!> FT(:,:,1) = F~I, FT(:,:,2) = F~A (MO, all orbitals; SO_HessVec_Fock) for the rotation R and the
!> orbitals CMO_Cur: one Fock_Build with the two densities as LK factor pairs (X = C_j, Y = (C R)_j;
!> X = C_v, Y = (C R D)_v), outputs 4 J[D] - (K[D] + K[D]^T) (REC, symmetrised exchange).
!> Scr = .false.: no LK screening (dmpk 1e-14), for checks. Needs Cholesky/RI (the LK backend)
subroutine SO_Fock_Tilde(R,Scr,FT)
  real(kind=wp), intent(in) :: R(nOrbT,nOrbT)
  logical(kind=iwp), intent(in) :: Scr
  real(kind=wp), intent(out) :: FT(nOrbT,nOrbT,2)
  integer(kind=iwp) :: iC, ig0, iS, k, m, nb, nO, nXA(8), nXI(8), p, rc, t, u, uq
  real(kind=wp) :: cJ(2,2), cK(2,2), YNorm
  logical(kind=iwp) :: SymK(2)
  type(DSBA_Type), target :: DA, DI, F(2), XA, XI, YA, YI
  type(Fock_Dens) :: FD(2)
  type(Fock_Opt) :: Opt
  real(kind=wp), allocatable :: CR(:,:), Tmp(:,:)

  nXI(:) = 0
  nXA(:) = 0
  nXI(1:nSym) = nIsh(1:nSym)
  nXA(1:nSym) = nAsh(1:nSym)
  call Allocate_DT(XI,nBas,nXI,nSym)
  call Allocate_DT(YI,nBas,nXI,nSym)
  call Allocate_DT(XA,nBas,nXA,nSym)
  call Allocate_DT(YA,nBas,nXA,nSym)
  call Allocate_DT(DI,nBas,nBas,nSym)
  call Allocate_DT(DA,nBas,nBas,nSym)
  call Allocate_DT(F(1),nBas,nBas,nSym)
  call Allocate_DT(F(2),nBas,nBas,nSym)
  F(1)%A0(:) = Zero
  F(2)%A0(:) = Zero
  iC = 0
  ig0 = 0
  do iS=1,nSym
    nb = nBas(iS)
    nO = nOrbSO(iS)
    call mma_allocate(CR,nb,max(1,nO),Label='SO_CR')
    ! (C R)(:,q) = sum_p C(:,p) R(p,q) within the irrep
    CR(:,:) = Zero
    if (nO > 0) call DGEMM_('N','N',nb,nO,nO,One,CMO_Cur(iC+1),nb,R(ig0+1,ig0+1),nOrbT,Zero,CR,nb)
    do k=1,nIsh(iS)
      p = nFro(iS)+k
      XI%SB(iS)%A2(:,k) = CMO_Cur(iC+(p-1)*nb+1:iC+p*nb)
      YI%SB(iS)%A2(:,k) = CR(:,p)
    end do
    do t=1,nAsh(iS)
      p = nFro(iS)+nIsh(iS)+t
      XA%SB(iS)%A2(:,t) = CMO_Cur(iC+(p-1)*nb+1:iC+p*nb)
      YA%SB(iS)%A2(:,t) = Zero
      do u=1,nAsh(iS)
        uq = nFro(iS)+nIsh(iS)+u
        YA%SB(iS)%A2(:,t) = YA%SB(iS)%A2(:,t)+Dact(ActOf(ig0+p),ActOf(ig0+uq))*CR(:,uq)
      end do
    end do
    DI%SB(iS)%A2(:,:) = Zero
    DA%SB(iS)%A2(:,:) = Zero
    if (nIsh(iS) > 0) call DGEMM_('N','T',nb,nb,nIsh(iS),One,XI%SB(iS)%A2,nb,YI%SB(iS)%A2,nb,Zero,DI%SB(iS)%A2,nb)
    if (nAsh(iS) > 0) call DGEMM_('N','T',nb,nb,nAsh(iS),One,XA%SB(iS)%A2,nb,YA%SB(iS)%A2,nb,Zero,DA%SB(iS)%A2,nb)
    call mma_deallocate(CR)
    iC = iC+nb**2
    ig0 = ig0+nO
  end do
  YNorm = sqrt(sum(R(:,:)**2))
  if (Scr) then
    ! the screening of RASSCF's own Fock builds (CHO_CAS_DRV): damping dmpK, threshold from the
    ! current convergence level |CBLBM|; the per-orbital cut that two-set densities need
    Opt = Fock_Opt(Backend=Fock_ChoLK,nScreen=nScreen,dmpk=dmpK,dFmat=abs(CBLBM),LKExactBound=.false.,LKOrbCut=.true.)
  else
    Opt = Fock_Opt(Backend=Fock_ChoLK,nScreen=nScreen,dmpk=Dmpk_NoScreen,dFmat=abs(CBLBM),LKExactBound=.false.,LKOrbCut=.true.)
  end if
  call Fock_Dens_Set(FD(1),1,nBas,rc,DAO=DI,X=XI,nX=nXI,Y=YI,YNorm=YNorm)
  if (rc == Fock_OK) call Fock_Dens_Set(FD(2),1,nBas,rc,DAO=DA,X=XA,nX=nXA,Y=YA,YNorm=YNorm)
  if (rc == Fock_OK) then
    cJ(:,:) = Zero
    cK(:,:) = Zero
    cJ(1,1) = Four
    cK(1,1) = -One
    cJ(2,2) = Four
    cK(2,2) = -One
    SymK(:) = .true.
    call Fock_Build(rc,FD,F,cJ,cK,Opt,SymK=SymK)
  end if
  if (rc /= Fock_OK) call SysAbendMsg('SO_Fock_Tilde','Fock_Build failed for the one-index-transformed densities', &
                                      '(the one-step orbital Hessian needs it)')
  ! to the MO basis: FT(p,q) = C_p^T F C_q per irrep
  FT(:,:,:) = Zero
  iC = 0
  ig0 = 0
  do iS=1,nSym
    nb = nBas(iS)
    nO = nOrbSO(iS)
    if (nO > 0) then
      call mma_allocate(Tmp,nb,nO,Label='SO_FTmp')
      do m=1,2
        call DGEMM_('N','N',nb,nO,nb,One,F(m)%SB(iS)%A2,nb,CMO_Cur(iC+1),nb,Zero,Tmp,nb)
        call DGEMM_('T','N',nO,nO,nb,One,CMO_Cur(iC+1),nb,Tmp,nb,Zero,FT(ig0+1,ig0+1,m),nOrbT)
      end do
      call mma_deallocate(Tmp)
    end if
    iC = iC+nb**2
    ig0 = ig0+nO
  end do
  call Deallocate_DT(XI)
  call Deallocate_DT(YI)
  call Deallocate_DT(XA)
  call Deallocate_DT(YA)
  call Deallocate_DT(DI)
  call Deallocate_DT(DA)
  call Deallocate_DT(F(1))
  call Deallocate_DT(F(2))
end subroutine SO_Fock_Tilde

!> J^tu, K^tu from the result of SO_JK2_Res into JM, KM, in both slot orders: J^ut = J^tu,
!> K^ut = (K^tu)^T. Res is walked in the order of its layout (Cho_JK2 module header): sym(u), then
!> sym(t) <= sym(u), then u, then t (t <= u when the irreps are equal); per pair the J block, then
!> the K block, each over sym(p) with sym(q) = sym(p) x sym(t) x sym(u)
subroutine SO_JK2_Fill(Res,iOff)
  real(kind=wp), intent(in) :: Res(*)
  integer(kind=iwp), intent(in) :: iOff(8)
  integer(kind=iwp) :: iR, nP, nT, p0, q, q0, sp, sq, st, Stu, su, t, tg, u, ug

  iR = 0
  do su=1,nSym
    do st=1,su
      Stu = Mul(st,su)
      do u=1,nAsh(su)
        nT = nAsh(st)
        if (st == su) nT = u
        do t=1,nT
          ! t, u are active orbitals (Typ_Act): Slot = ActOf > 0 in the compact mode
          tg = Slot(iOff(st)+nFro(st)+nIsh(st)+t)
          ug = Slot(iOff(su)+nFro(su)+nIsh(su)+u)
          ! J^tu_pq = (pq|tu)
          do sp=1,nSym
            sq = Mul(sp,Stu)
            nP = nOrbSO(sp)
            p0 = iOff(sp)
            q0 = iOff(sq)
            do q=1,nOrbSO(sq)
              JM(p0+1:p0+nP,q0+q,tg,ug) = Res(iR+(q-1)*nP+1:iR+q*nP)
              JM(p0+1:p0+nP,q0+q,ug,tg) = Res(iR+(q-1)*nP+1:iR+q*nP)
            end do
            iR = iR+nP*nOrbSO(sq)
          end do
          ! K^tu_pq = (pt|qu)
          do sp=1,nSym
            sq = Mul(sp,Stu)
            nP = nOrbSO(sp)
            p0 = iOff(sp)
            q0 = iOff(sq)
            do q=1,nOrbSO(sq)
              KM(p0+1:p0+nP,q0+q,tg,ug) = Res(iR+(q-1)*nP+1:iR+q*nP)
              KM(q0+q,p0+1:p0+nP,ug,tg) = Res(iR+(q-1)*nP+1:iR+q*nP)
            end do
            iR = iR+nP*nOrbSO(sq)
          end do
        end do
      end do
    end do
  end do

end subroutine SO_JK2_Fill

!> FA, A and the energies from the integrals and the current densities
subroutine SO_Derived()

  call FA_And_A(Dact,Gam,One,FA,AM)
  call Set_Energies()
  call SO_Build_GOp()
end subroutine SO_Derived

!> E_Core (nuclear repulsion and the frozen + inactive part) and E_Cur (energy for the fixed
!> densities) from H, FI and the columns JM(Act(t),Act(u),v,w) = (tu|vw)
subroutine Set_Energies()
  integer(kind=iwp) :: i, kg
  real(kind=wp) :: PotNuc

  call Get_dScalar('PotNuc',PotNuc)
  E_Cur = PotNuc+E_Fixed
  do kg=1,nOcc
    i = Occ(kg)
    if (Typ(i) <= Typ_Inact) E_Cur = E_Cur+H(i,i)+FI(i,i)
  end do
  E_Core = E_Cur
  E_Cur = SO_Energy_Dens(Dact,Gam)
end subroutine Set_Energies

!> FAx = sum_tu Dm_tu (J^tu - K^tu/2) and the A matrix Ax (header) for the
!> active densities Dm (nAct x nAct) and Gm (2-RDM, normalized as Gam) and
!> the weight Wgt of the inactive part, A_ri = 2 (Wgt FI_ri + FAx_ri):
!> Wgt = 1 for the densities of a normalized state, <L|R> for transition
!> densities (A is linear in Wgt, Dm, Gm)
subroutine FA_And_A(Dm,Gm,Wgt,FAx,Ax)
  real(kind=wp), intent(in) :: Dm(nAct,nAct), Gm(nAct,nAct,nAct,nAct), Wgt
  real(kind=wp), intent(out) :: FAx(nOrbT,nOrbT), Ax(nOrbT,nOrbT)
  integer(kind=iwp) :: t, u

  call Point_Guard('FA_And_A')
  FAx(:,:) = Zero
  do t=1,nAct
    do u=1,nAct
      FAx(:,:) = FAx(:,:)+Dm(t,u)*(JM(:,:,Slot(Act(t)),Slot(Act(u)))-Half*KM(:,:,Slot(Act(t)),Slot(Act(u))))
    end do
  end do
  call A_From_FA(Dm,Gm,Wgt,FAx,Ax)
end subroutine FA_And_A

!> The A matrix Ax of FA_And_A for given FAx (the active Fock matrix of Dm): needs FI and the
!> columns JM(:,u,v,w) (u, v, w active) only, so it is valid in the point mode
subroutine A_From_FA(Dm,Gm,Wgt,FAx,Ax)
  real(kind=wp), intent(in) :: Dm(nAct,nAct), Gm(nAct,nAct,nAct,nAct), Wgt, FAx(nOrbT,nOrbT)
  real(kind=wp), intent(out) :: Ax(nOrbT,nOrbT)
  integer(kind=iwp) :: i, kg, t, u, v, w

  Ax(:,:) = Zero
  do kg=1,nOcc
    i = Occ(kg)
    if (Typ(i) <= Typ_Inact) Ax(:,i) = Two*(Wgt*FI(:,i)+FAx(:,i))
  end do
  do t=1,nAct
    do u=1,nAct
      Ax(:,Act(t)) = Ax(:,Act(t))+FI(:,Act(u))*Dm(u,t)
      do v=1,nAct
        do w=1,nAct
          ! (ru|vw) = J^vw_ru
          Ax(:,Act(t)) = Ax(:,Act(t))+JM(:,Act(u),Slot(Act(v)),Slot(Act(w)))*Gm(u,t,v,w)
        end do
      end do
    end do
  end do
end subroutine A_From_FA

!> Active densities in the square layout of the CI solvers (AS_Solver
!> ci_transition_rdms: Dsq(t+(u-1)*nAct) = <L|E_tu|R>, Psq(iTri(tu,vx)) =
!> <L|e_tuvx|R>, tu = t+(u-1)*nAct) as Dm, Gm of this module, symmetrized
!> over L and R (<R|E_tu|L> = <L|E_ut|R> for real vectors) and over the
!> index pairs: Dm = (D^LR + D^RL)/2; Gm the same for the 2-RDM, then
!> symmetric in (v,x) (the integrals are), which makes it symmetric in (t,u).
!> For L = R these are the state densities (as RASSCF's DMAT, PMAT)
subroutine SO_Sq_Densities(Dsq,Psq,Dm,Gm)
  real(kind=wp), intent(in) :: Dsq(nAct**2), Psq(nTri_Elem(nAct**2))
  real(kind=wp), intent(out) :: Dm(nAct,nAct), Gm(nAct,nAct,nAct,nAct)
  integer(kind=iwp) :: t, u, v, x
  do u=1,nAct
    do t=1,nAct
      Dm(t,u) = Half*(Dsq(Sq(t,u))+Dsq(Sq(u,t)))
    end do
  end do
  do x=1,nAct
    do v=1,nAct
      do u=1,nAct
        do t=1,nAct
          Gm(t,u,v,x) = Quart*(Psq(iTri(Sq(t,u),Sq(v,x)))+Psq(iTri(Sq(u,t),Sq(x,v)))+Psq(iTri(Sq(t,u),Sq(x,v)))+ &
                                 Psq(iTri(Sq(u,t),Sq(v,x))))
        end do
      end do
    end do
  end do

  contains

  pure function Sq(a,b) result(ab)
    integer(kind=iwp), intent(in) :: a, b
    integer(kind=iwp) :: ab
    ab = a+(b-1)*nAct
  end function Sq

end subroutine SO_Sq_Densities

!> Largest difference between the densities Dm, Gm and the current ones of
!> the module (Dact, Gam; from SO_Dense_Setup / SO_Set_Densities)
function SO_Dens_Diff(Dm,Gm) result(Diff)
  real(kind=wp), intent(in) :: Dm(nAct,nAct), Gm(nAct,nAct,nAct,nAct)
  real(kind=wp) :: Diff
  Diff = max(maxval(abs(Dm(:,:)-Dact(1:nAct,1:nAct))),maxval(abs(Gm(:,:,:,:)-Gam(1:nAct,1:nAct,1:nAct,1:nAct))))
end function SO_Dens_Diff

!> Orbital gradient G = 2 (A - A^T) (as SO_Gradient) for the densities Dm,
!> Gm and the inactive weight Wgt (FA_And_A), current integrals; the module
!> densities are not changed. With the symmetrized transition densities
!> between the state c and a CI direction dc orthogonal to it (Wgt = 0),
!> 2 G is the orbital-CI block of the Hessian times dc, H_oc dc
subroutine SO_Gradient_Dens(Dm,Gm,Wgt,G)
  real(kind=wp), intent(in) :: Dm(nAct,nAct), Gm(nAct,nAct,nAct,nAct), Wgt
  real(kind=wp), intent(out) :: G(nOrbT,nOrbT)
  real(kind=wp), allocatable :: Ax(:,:), FAx(:,:)
  call mma_allocate(FAx,nOrbT,nOrbT,Label='SO_FAx')
  call mma_allocate(Ax,nOrbT,nOrbT,Label='SO_Ax')
  call FA_And_A(Dm,Gm,Wgt,FAx,Ax)
  G(:,:) = Two*(Ax(:,:)-transpose(Ax(:,:)))
  call mma_deallocate(FAx)
  call mma_deallocate(Ax)
end subroutine SO_Gradient_Dens

!> Energy for the current integrals and the active densities Dm, Gm (as
!> FA_And_A) of a normalized state or an average of normalized states:
!> E_Core + sum_tu FI_tu Dm_tu + 1/2 sum_tuvw (tu|vw) Gm_tu,vw
function SO_Energy_Dens(Dm,Gm) result(E)
  real(kind=wp), intent(in) :: Dm(nAct,nAct), Gm(nAct,nAct,nAct,nAct)
  real(kind=wp) :: E
  integer(kind=iwp) :: t, u, v, w
  E = E_Core
  do t=1,nAct
    do u=1,nAct
      E = E+FI(Act(t),Act(u))*Dm(t,u)
      do v=1,nAct
        do w=1,nAct
          E = E+Half*JM(Act(t),Act(u),Slot(Act(v)),Slot(Act(w)))*Gm(t,u,v,w)
        end do
      end do
    end do
  end do
end function SO_Energy_Dens

!> First-order change of the active-space Hamiltonian for the orbitals
!> C exp(R) (R antisymmetric, non-redundant rotations; C' = C (1 + R) to
!> first order), in the formats of the CI solvers (as SO_Pack_H2: h1 packed
!> triangle over the global active index with the core-energy change spread
!> over the diagonal, dEc/nEl; g2 packed (tu,vx); dEc separately):
!>   g~_tuvx = sum_p [R_pt (pu|vx) + R_pu (tp|vx) + R_pv (tu|px) + R_px (tu|vp)],
!>   h~_tu   = sum_p [R_pt FI_pu + R_pu FI_tp]
!>             + sum_pi R_pi [4 (tu|pi) - (tp|iu) - (ti|pu)]   (change of FI),
!>   dEc     = 4 sum_pi R_pi FI_pi                             (i inactive),
!> with (pu|vx) = J^vx_pu, (tu|pi) = J^tu_pi, (tp|iu) = K^tu_pi, (ti|pu) = K^ut_pi:
!> only the pairs with two active indices, so valid in the compact mode too.
!> The linear part of SO_Pack_H2 (KKW-I Eqs. 22-24), cf. MCLR's one-index
!> transformed integrals (RInt_Generic, Read2_2).
subroutine SO_First_Order_H(R,nEl,h1,g2,dEc)
  real(kind=wp), intent(in) :: R(nOrbT,nOrbT)
  integer(kind=iwp), intent(in) :: nEl
  real(kind=wp), intent(out) :: h1(nTri_Elem(nAct)), g2(nTri_Elem(nTri_Elem(nAct))), dEc
  integer(kind=iwp) :: i, ig, t, u, v, x
  real(kind=wp), allocatable :: Gt(:,:,:,:), Ht(:,:), Y(:,:,:,:)

  call Point_Guard('SO_First_Order_H')
  call mma_allocate(Ht,nAct,nAct,Label='SO_Ht')
  call mma_allocate(Y,nAct,nAct,nAct,nAct,Label='SO_Y')
  call mma_allocate(Gt,nAct,nAct,nAct,nAct,Label='SO_Gt')
  dEc = Zero
  do ig=1,nOcc
    i = Occ(ig)
    if (Typ(i) <= Typ_Inact) dEc = dEc+Four*dot_product(R(:,i),FI(:,i))
  end do
  do u=1,nAct
    do t=1,nAct
      Ht(t,u) = dot_product(R(:,Act(t)),FI(:,Act(u)))+dot_product(R(:,Act(u)),FI(Act(t),:))
      do ig=1,nOcc
        i = Occ(ig)
        if (Typ(i) > Typ_Inact) cycle
        Ht(t,u) = Ht(t,u)+dot_product(R(:,i),Four*JM(:,i,Slot(Act(t)),Slot(Act(u)))-KM(:,i,Slot(Act(t)),Slot(Act(u))) &
                                                 -KM(:,i,Slot(Act(u)),Slot(Act(t))))
      end do
    end do
  end do
  ! Y(t,u,v,x) = sum_p R_pt (pu|vx) = sum_p R_pt J^vx_pu; g~ = Y + its index permutations
  do x=1,nAct
    do v=1,nAct
      do u=1,nAct
        do t=1,nAct
          Y(t,u,v,x) = dot_product(R(:,Act(t)),JM(:,Act(u),Slot(Act(v)),Slot(Act(x))))
        end do
      end do
    end do
  end do
  do x=1,nAct
    do v=1,nAct
      do u=1,nAct
        do t=1,nAct
          Gt(t,u,v,x) = Y(t,u,v,x)+Y(u,t,v,x)+Y(v,x,t,u)+Y(x,v,t,u)
        end do
      end do
    end do
  end do
  call Pack_Active(Ht,Gt,dEc,nEl,h1,g2)
  call mma_deallocate(Ht)
  call mma_deallocate(Y)
  call mma_deallocate(Gt)
end subroutine SO_First_Order_H

!> C = C0 exp(Fac R), per irrep (SO_Exp_Matrix): R (nR x nR,
!> antisymmetric) in the global orbital index of this module, irrep blocks
!> of nOrbSO orbitals (also after SO_Dense_Free, hence the explicit nR)
subroutine SO_Exp_Rotate(C0,nR,R,Fac,C)
  integer(kind=iwp), intent(in) :: nR
  real(kind=wp), intent(in) :: C0(nTot2), R(nR,nR), Fac
  real(kind=wp), intent(out) :: C(nTot2)
  integer(kind=iwp) :: iOffC, iOffG, iSym, n, nB
  real(kind=wp), allocatable :: Rb(:,:), U(:,:)
  C(:) = C0(:)
  iOffC = 0
  iOffG = 0
  do iSym=1,nSym
    n = nOrbSO(iSym)
    nB = nBas(iSym)
    if (n > 0) then
      call mma_allocate(U,n,n,Label='U')
      call mma_allocate(Rb,n,n,Label='Rb')
      Rb(:,:) = R(iOffG+1:iOffG+n,iOffG+1:iOffG+n)
      call SO_Exp_Matrix(n,Rb,Fac,U)
      call DGEMM_('N','N',nB,n,n,One,C0(iOffC+1),nB,U,n,Zero,C(iOffC+1),nB)
      call mma_deallocate(U)
      call mma_deallocate(Rb)
    end if
    iOffC = iOffC+nB**2
    iOffG = iOffG+n
  end do
end subroutine SO_Exp_Rotate

!> U = exp(Fac A) for the n x n matrix A (Taylor series, 40 terms; for the
!> rotation generators here, |Fac A| <~ 1)
subroutine SO_Exp_Matrix(n,A,Fac,U)
  integer(kind=iwp), intent(in) :: n
  real(kind=wp), intent(in) :: A(n,n), Fac
  real(kind=wp), intent(out) :: U(n,n)
  integer(kind=iwp) :: k
  real(kind=wp), allocatable :: B(:,:), T(:,:), W(:,:)
  call mma_allocate(B,n,n,Label='B')
  call mma_allocate(T,n,n,Label='T')
  call mma_allocate(W,n,n,Label='W')
  B(:,:) = Fac*A(:,:)
  U(:,:) = Zero
  T(:,:) = Zero
  do k=1,n
    U(k,k) = One
    T(k,k) = One
  end do
  do k=1,40
    call DGEMM_('N','N',n,n,n,One/real(k,kind=wp),T,n,B,n,Zero,W,n)
    T(:,:) = W(:,:)
    U(:,:) = U(:,:)+T(:,:)
  end do
  call mma_deallocate(B)
  call mma_deallocate(T)
  call mma_deallocate(W)
end subroutine SO_Exp_Matrix

function SO_Energy() result(E)
  real(kind=wp) :: E
  E = E_Cur
end function SO_Energy

!> g_pq = dE/dR_pq (p > q) at R = 0, stored antisymmetric: g = 2 (A - A^T)
subroutine SO_Gradient(G)
  real(kind=wp), intent(out) :: G(nOrbT,nOrbT)
  G(:,:) = Two*(AM(:,:)-transpose(AM(:,:)))
end subroutine SO_Gradient

!> The G^ql operators (Eqs. 13-16, KKW-I) for the current integrals and
!> densities, as matrices GOp(:,:,q,l) with S(:,q) = sum_l GOp(:,:,q,l) X(:,l)
subroutine SO_Build_GOp()
  integer(kind=iwp) :: il, iq, l, lg, ls, nl, nq, ol, oq, q, qg, qs, t, u, v, vg, w
  real(kind=wp) :: Fac

  call Point_Guard('SO_Build_GOp')
  ! only the block rows sym(q) x columns sym(l) of G^ql are used
  ! (SO_GContract, SO_Hess_Diag); the rest is left undefined. Compact mode:
  ! only the active q, l (the other blocks need the inactive pairs)
  if (.not. allocated(GOp)) then
    if (Compact) then
      call mma_allocate(GOp,nOrbT,nOrbT,nAct,nAct,Label='SO_GOp')
    else
      call mma_allocate(GOp,nOrbT,nOrbT,nOcc,nOcc,Label='SO_GOp')
    end if
  end if
  do qg=1,nOcc
    q = Occ(qg)
    iq = SymOf(q)
    oq = iOffB(iq)
    nq = nOrbB(iq)
    do lg=1,nOcc
      l = Occ(lg)
      il = SymOf(l)
      ol = iOffB(il)
      nl = nOrbB(il)
      qs = Slot(q)
      ls = Slot(l)
      if (qs*ls == 0) cycle
      associate(Gb => GOp(oq+1:oq+nq,ol+1:ol+nl,qs,ls))
        if ((Typ(q) <= Typ_Inact) .and. (Typ(l) <= Typ_Inact)) then
          ! G^ij = 2 [F delta_ij + L^ij],  L^ij_ps = 4 K^ij_ps - K^ij_sp - J^ij_ps
          Gb(:,:) = Two*(Four*KM(oq+1:oq+nq,ol+1:ol+nl,qg,lg)-transpose(KM(ol+1:ol+nl,oq+1:oq+nq,qg,lg)) &
                         -JM(oq+1:oq+nq,ol+1:ol+nl,qg,lg))
          if (q == l) Gb(:,:) = Gb(:,:)+Two*(FI(oq+1:oq+nq,ol+1:ol+nl)+FA(oq+1:oq+nq,ol+1:ol+nl))
        else if ((Typ(q) == Typ_Act) .and. (Typ(l) <= Typ_Inact)) then
          ! G^tj_ps = sum_v D_tv L^vj_ps
          t = ActOf(q)
          Gb(:,:) = Zero
          do v=1,nAct
            vg = Slot(Act(v))
            if (Dact(t,v) == Zero) cycle
            Gb(:,:) = Gb(:,:)+Dact(t,v)*(Four*KM(oq+1:oq+nq,ol+1:ol+nl,vg,lg)-transpose(KM(ol+1:ol+nl,oq+1:oq+nq,vg,lg)) &
                                         -JM(oq+1:oq+nq,ol+1:ol+nl,vg,lg))
          end do
        else if ((Typ(q) <= Typ_Inact) .and. (Typ(l) == Typ_Act)) then
          ! G^jt_ps = G^tj_sp
          t = ActOf(l)
          Gb(:,:) = Zero
          do v=1,nAct
            vg = Slot(Act(v))
            if (Dact(t,v) == Zero) cycle
            Gb(:,:) = Gb(:,:)+Dact(t,v)*(Four*transpose(KM(ol+1:ol+nl,oq+1:oq+nq,vg,qg))-KM(oq+1:oq+nq,ol+1:ol+nl,vg,qg) &
                                         -transpose(JM(ol+1:ol+nl,oq+1:oq+nq,vg,qg)))
          end do
        else
          ! G^tu_ps = FI_ps D_tu + sum_vw [J^vw_ps G_tu,vw + 2 K^vw_ps G_tv,uw]
          t = ActOf(q)
          u = ActOf(l)
          Gb(:,:) = FI(oq+1:oq+nq,ol+1:ol+nl)*Dact(t,u)
          do v=1,nAct
            do w=1,nAct
              Fac = Gam(t,u,v,w)
              if (Fac /= Zero) Gb(:,:) = Gb(:,:)+Fac*JM(oq+1:oq+nq,ol+1:ol+nl,Slot(Act(v)),Slot(Act(w)))
              Fac = Gam(t,v,u,w)
              if (Fac /= Zero) Gb(:,:) = Gb(:,:)+Two*Fac*KM(oq+1:oq+nq,ol+1:ol+nl,Slot(Act(v)),Slot(Act(w)))
            end do
          end do
        end if
      end associate
    end do
  end do
end subroutine SO_Build_GOp

!> S(:,q) = sum_l G^ql X(:,l), q, l occupied (S(:,a) = 0 for secondary a);
!> with S(T) the matrix B = A + S(T) of Eq. (19)
subroutine SO_GContract(X,S)
  real(kind=wp), intent(in) :: X(nOrbT,nOrbT)
  real(kind=wp), intent(out) :: S(nOrbT,nOrbT)
  call Need_All_Pairs('SO_GContract')
  call GContract_With(nOcc,Occ,X,S)
end subroutine SO_GContract

!> The contraction S(:,q) = sum_l G^ql X(:,l) of the compact mode, for X with
!> nonzero elements X(s,l) only where s or l is active (the active rotations
!> R_A of SO_HessVec_Mixed). Formed are the elements needed there: S(:,t) for
!> active t and S(t,i) for active t, inactive i (the others are set to zero).
!> With L^wj_ps = 4 K^wj_ps - K^wj_sp - J^wj_ps (Eq. 13, KKW-I) and the
!> elements with two active indices from the active pairs,
!>   B_wv(p,j) = L^wj_pv = 4 KM(p,j,w,v) - JM(p,j,v,w) - KM(p,j,v,w)  (w, v active):
!>   G^tu      : GOp(:,:,t,u)
!>   G^tj_pv   = sum_w D_tw B_wv(p,j)                    (Eq. 15)
!>   G^iu_ts   = G^ui_st = sum_w D_uw B_wt(s,i)
!>   G^ij_tv   = 2 [F_tv delta_ij + 4 KM(i,j,t,v) - KM(i,j,v,t) - JM(i,j,t,v)]  (Eq. 14)
subroutine GContract_Compact(X,S)
  real(kind=wp), intent(in) :: X(nOrbT,nOrbT)
  real(kind=wp), intent(out) :: S(nOrbT,nOrbT)
  integer(kind=iwp) :: i, ig, j, jg, t, u, v, w
  real(kind=wp) :: c
  real(kind=wp), allocatable :: XD(:,:), Z(:,:)

  call Point_Guard('GContract_Compact')
  ! G^tu (both active)
  call GContract_With(nAct,Act,X,S)
  if (nAct == 0) return

  call mma_allocate(Z,nOrbT,nAct,Label='SO_Z')
  call mma_allocate(XD,nOrbT,nAct,Label='SO_XD')
  ! G^tj (t active, j inactive; X(v,j) with v active):
  ! S(:,t) += sum_w D_tw Z(:,w),  Z(:,w) = sum_vj B_wv(:,j) X(v,j)
  Z(:,:) = Zero
  do jg=1,nOcc
    j = Occ(jg)
    if (Typ(j) > Typ_Inact) cycle
    do v=1,nAct
      c = X(Act(v),j)
      if (c == Zero) cycle
      do w=1,nAct
        Z(:,w) = Z(:,w)+c*(Four*KM(:,j,w,v)-JM(:,j,v,w)-KM(:,j,v,w))
      end do
    end do
  end do
  do t=1,nAct
    do w=1,nAct
      if (Dact(t,w) /= Zero) S(:,Act(t)) = S(:,Act(t))+Dact(t,w)*Z(:,w)
    end do
  end do
  ! G^iu (i inactive, u active; row t active): S(t,i) += sum_ws B_wt(s,i) XD(s,w),
  ! XD(:,w) = sum_u D_wu X(:,u); and G^ij (i, j inactive; X(v,j) with v active)
  do w=1,nAct
    XD(:,w) = Zero
    do u=1,nAct
      if (Dact(w,u) /= Zero) XD(:,w) = XD(:,w)+Dact(w,u)*X(:,Act(u))
    end do
  end do
  do ig=1,nOcc
    i = Occ(ig)
    if (Typ(i) > Typ_Inact) cycle
    do t=1,nAct
      c = Zero
      do w=1,nAct
        c = c+Four*dot_product(KM(:,i,w,t),XD(:,w))-dot_product(JM(:,i,t,w),XD(:,w))-dot_product(KM(:,i,t,w),XD(:,w))
      end do
      do v=1,nAct
        c = c+Two*(FI(Act(t),Act(v))+FA(Act(t),Act(v)))*X(Act(v),i)
        do jg=1,nOcc
          j = Occ(jg)
          if (Typ(j) > Typ_Inact) cycle
          c = c+Two*(Four*KM(i,j,t,v)-KM(i,j,v,t)-JM(i,j,t,v))*X(Act(v),j)
        end do
      end do
      S(Act(t),i) = S(Act(t),i)+c
    end do
  end do
  call mma_deallocate(Z)
  call mma_deallocate(XD)
end subroutine GContract_Compact

!> S(:,q) = sum_l GOp(:,:,q,l) X(:,l) for q, l in the orbital list List(1:n)
!> (global indices) whose pair index in GOp is the position in the list:
!> Occ (all occupied orbitals) or, in the compact mode, Act. Only the
!> (sym q, sym l) blocks of GOp are used; S(:,p) = 0 for p not in the list
subroutine GContract_With(n,List,X,S)
  integer(kind=iwp), intent(in) :: n, List(n)
  real(kind=wp), intent(in) :: X(nOrbT,nOrbT)
  real(kind=wp), intent(out) :: S(nOrbT,nOrbT)
  integer(kind=iwp) :: il, iq, lg, ol, oq, qg

  call Point_Guard('GContract_With')
  ! S and X are totally symmetric: only the (sym q, sym l) block of G^ql
  S(:,:) = Zero
  do qg=1,n
    iq = SymOf(List(qg))
    oq = iOffB(iq)
    do lg=1,n
      il = SymOf(List(lg))
      ol = iOffB(il)
      call DGEMV_('N',nOrbB(iq),nOrbB(il),One,GOp(oq+1,ol+1,qg,lg),nOrbT,X(ol+1,List(lg)),1,One,S(oq+1,List(qg)),1)
    end do
  end do
end subroutine GContract_With

!> Diagonal of the orbital Hessian at U = 1 for the rotations (Lp(i),Lq(i)),
!> Lq occupied, as used in the AH matrix (HR(p,q) for R = E_pq - E_qp):
!> -2 (A_pp + A_qq) + 2 [G^qq_pp - G^qp_pq - G^pq_qp + G^pp_qq] (p terms if p occupied)
subroutine SO_Hess_Diag(nP,Lp,Lq,Dg)
  integer(kind=iwp), intent(in) :: nP, Lp(nP), Lq(nP)
  real(kind=wp), intent(out) :: Dg(nP)
  integer(kind=iwp) :: i, p, q
  call Point_Guard('SO_Hess_Diag')
  if (.not. Compact) then
    call Hess_Diag_With(AM,GOp,nP,Lp,Lq,Dg)
    return
  end if
  ! compact mode: valid only for the rotations with an active orbital; for
  ! the inactive-virtual rotations the elements that need the inactive pairs
  ! are taken as zero, so those values are placeholders (AH_Davidson replaces
  ! them by the diagonal of the effective model, SO_Hess_Diag_Eff)
  do i=1,nP
    p = Lp(i)
    q = Lq(i)
    Dg(i) = -Two*(AM(p,p)+AM(q,q))+Two*G_Elem(p,p,q,q)
    if (OccOf(p) > 0) Dg(i) = Dg(i)+Two*(G_Elem(q,q,p,p)-G_Elem(p,q,q,p)-G_Elem(q,p,p,q))
  end do
end subroutine SO_Hess_Diag

!> One element G^ql_ps (q, l occupied) in the compact mode, by the formulas of
!> GContract_Compact; zero where it needs the integrals of the inactive pairs
function G_Elem(p,s,q,l) result(G)
  integer(kind=iwp), intent(in) :: p, s, q, l
  real(kind=wp) :: G
  integer(kind=iwp) :: t, u, v, w
  logical(kind=iwp) :: Al, Ap, Aq, As
  call Point_Guard('G_Elem')
  Ap = (Typ(p) == Typ_Act)
  As = (Typ(s) == Typ_Act)
  Aq = (Typ(q) == Typ_Act)
  Al = (Typ(l) == Typ_Act)
  G = Zero
  if (Aq .and. Al) then
    G = GOp(p,s,ActOf(q),ActOf(l))
  else if (Aq .and. As) then
    ! G^tj_pv = sum_w D_tw B_wv(p,j)
    t = ActOf(q)
    v = ActOf(s)
    do w=1,nAct
      G = G+Dact(t,w)*(Four*KM(p,l,w,v)-JM(p,l,v,w)-KM(p,l,v,w))
    end do
  else if (Al .and. Ap) then
    ! G^iu_ts = sum_w D_uw B_wt(s,i)
    u = ActOf(l)
    t = ActOf(p)
    do w=1,nAct
      G = G+Dact(u,w)*(Four*KM(s,q,w,t)-JM(s,q,t,w)-KM(s,q,t,w))
    end do
  else if ((.not. (Aq .or. Al)) .and. Ap .and. As) then
    t = ActOf(p)
    v = ActOf(s)
    G = Two*(Four*KM(q,l,t,v)-KM(q,l,v,t)-JM(q,l,t,v))
    if (q == l) G = G+Two*(FI(p,s)+FA(p,s))
  end if
end function G_Elem

!> The diagonal for the effective (super-CI) model (SO_Build_Eff)
subroutine SO_Hess_Diag_Eff(nP,Lp,Lq,Dg)
  integer(kind=iwp), intent(in) :: nP, Lp(nP), Lq(nP)
  real(kind=wp), intent(out) :: Dg(nP)
  integer(kind=iwp) :: i, p, q
  ! Hess_Diag_With with the G operators of the effective model: G^qq_pp =
  ! 2 F_pp (q inactive) or F_pp D_qq (q active), the same with p and q
  ! exchanged if p is occupied; the G^qp/G^pq terms vanish (p, q of different types)
  do i=1,nP
    p = Lp(i)
    q = Lq(i)
    Dg(i) = -Two*(AM_E(p,p)+AM_E(q,q))+Two*F_E(p,p)*Occ_Weight(q)
    if (OccOf(p) > 0) Dg(i) = Dg(i)+Two*F_E(q,q)*Occ_Weight(p)
  end do
end subroutine SO_Hess_Diag_Eff

!> The occupation weight of an occupied orbital in the effective model:
!> 2 (frozen or inactive) or D_tt (active)
function Occ_Weight(q) result(W)
  integer(kind=iwp), intent(in) :: q
  real(kind=wp) :: W
  if (Typ(q) == Typ_Act) then
    W = Dact(ActOf(q),ActOf(q))
  else
    W = Two
  end if
end function Occ_Weight

!> Hessian diagonal from A2 (A matrix) and G4 (G operators), see SO_Hess_Diag
subroutine Hess_Diag_With(A2,G4,nP,Lp,Lq,Dg)
  real(kind=wp), intent(in) :: A2(nOrbT,nOrbT), G4(nOrbT,nOrbT,nOcc,nOcc)
  integer(kind=iwp), intent(in) :: nP, Lp(nP), Lq(nP)
  real(kind=wp), intent(out) :: Dg(nP)
  integer(kind=iwp) :: i, p, pg, q, qg
  do i=1,nP
    p = Lp(i)
    q = Lq(i)
    pg = OccOf(p)
    qg = OccOf(q)
    Dg(i) = -Two*(A2(p,p)+A2(q,q))+Two*G4(p,p,qg,qg)
    if (pg > 0) Dg(i) = Dg(i)+Two*(G4(q,q,pg,pg)-G4(p,q,qg,pg)-G4(q,p,pg,qg))
  end do
end subroutine Hess_Diag_With

!> HR = Hessian times the rotation R (antisymmetric), as an antisymmetric
!> matrix: Y = A R^T + R^T A + 2 sum_ls G^ql_ps R_sl,  HR = Y - Y^T
subroutine SO_HessVec(R,HR)
  real(kind=wp), intent(in) :: R(nOrbT,nOrbT)
  real(kind=wp), intent(out) :: HR(nOrbT,nOrbT)
  call HessVec_With(AM,R,HR,.false.)
end subroutine SO_HessVec

!> Hessian times R at U = 1 for A2 (A matrix) and the G operators (GOp, or
!> the effective model if Eff): Y = A R^T + R^T A + 2 sum_ls G^ql_ps R_sl,
!> HR = Y - Y^T
subroutine HessVec_With(A2,R,HR,Eff)
  real(kind=wp), intent(in) :: A2(nOrbT,nOrbT), R(nOrbT,nOrbT)
  real(kind=wp), intent(out) :: HR(nOrbT,nOrbT)
  logical(kind=iwp), intent(in) :: Eff
  real(kind=wp), allocatable :: S(:,:), Y(:,:)

  call mma_allocate(Y,nOrbT,nOrbT,Label='Y')
  call mma_allocate(S,nOrbT,nOrbT,Label='S')
  if (Eff) then
    call GContract_Eff(R,S)
  else if (Compact) then
    call GContract_Compact(R,S)
  else
    call GContract_With(nOcc,Occ,R,S)
  end if
  Y(:,:) = Two*S(:,:)
  call SO_SymGemm('BB','N','T',One,A2,R,One,Y)
  call SO_SymGemm('BB','T','N',One,R,A2,One,Y)
  HR(:,:) = Y(:,:)-transpose(Y(:,:))
  call mma_deallocate(Y)
  call mma_deallocate(S)
end subroutine HessVec_With

!> The effective (super-CI) model of SO-SCI (KKW-II Eq. 16): A and G
!> operators of E_eff = sum_pq (U^T F U)_pq D_pq with F = FI + FA of the
!> current orbitals and D the total 1-RDM (2 for inactive, Dact for active),
!> i.e. the exact formulas with all two-electron integrals zero and h -> F
subroutine SO_Build_Eff()
  integer(kind=iwp) :: i, kg, t, u
  if (.not. allocated(AM_E)) then
    call mma_allocate(AM_E,nOrbT,nOrbT,Label='SO_AM_E')
    call mma_allocate(F_E,nOrbT,nOrbT,Label='SO_F_E')
  end if
  F_E(:,:) = FI(:,:)+FA(:,:)
  AM_E(:,:) = Zero
  do kg=1,nOcc
    i = Occ(kg)
    if (Typ(i) <= Typ_Inact) AM_E(:,i) = Two*F_E(:,i)
  end do
  do t=1,nAct
    do u=1,nAct
      AM_E(:,Act(t)) = AM_E(:,Act(t))+F_E(:,Act(u))*Dact(u,t)
    end do
  end do
end subroutine SO_Build_Eff

!> S(:,q) = sum_l G^ql_eff X(:,l) for the effective model: 2 F X(:,i) for
!> inactive (and frozen) i, sum_u D_tu F X(:,u) for active t; X, S totally
!> symmetric, so only the irrep block of q is formed
subroutine GContract_Eff(X,S)
  real(kind=wp), intent(in) :: X(nOrbT,nOrbT)
  real(kind=wp), intent(out) :: S(nOrbT,nOrbT)
  integer(kind=iwp) :: iq, kg, oq, q, t, u
  S(:,:) = Zero
  do kg=1,nOcc
    q = Occ(kg)
    iq = SymOf(q)
    oq = iOffB(iq)
    if (Typ(q) <= Typ_Inact) then
      call DGEMV_('N',nOrbB(iq),nOrbB(iq),Two,F_E(oq+1,oq+1),nOrbT,X(oq+1,q),1,Zero,S(oq+1,q),1)
    else
      t = ActOf(q)
      do u=1,nAct
        if ((SymOf(Act(u)) /= iq) .or. (Dact(t,u) == Zero)) cycle
        call DGEMV_('N',nOrbB(iq),nOrbB(iq),Dact(t,u),F_E(oq+1,oq+1),nOrbT,X(oq+1,Act(u)),1,One,S(oq+1,q),1)
      end do
    end if
  end do
end subroutine GContract_Eff

!> Hessian times R for SO-SCI (KKW-II Eqs. 28-29): exact for the blocks
!> between two rotations with an active orbital (IsA true), the effective
!> model (SO_Build_Eff) for all blocks involving an inactive-virtual rotation:
!> HR = H_eff R + P_A (H - H_eff) R_A, R_A = R on the active rotations
subroutine SO_HessVec_Mixed(IsA,R,HR)
  logical(kind=iwp), intent(in) :: IsA(nOrbT,nOrbT)
  real(kind=wp), intent(in) :: R(nOrbT,nOrbT)
  real(kind=wp), intent(out) :: HR(nOrbT,nOrbT)
  real(kind=wp), allocatable :: HE(:,:), HX(:,:), RA(:,:)
  call mma_allocate(RA,nOrbT,nOrbT,Label='SO_RA')
  call mma_allocate(HX,nOrbT,nOrbT,Label='SO_HX')
  call mma_allocate(HE,nOrbT,nOrbT,Label='SO_HE')
  call HessVec_With(AM_E,R,HR,.true.)
  RA(:,:) = merge(R,Zero,IsA)
  call HessVec_With(AM,RA,HX,.false.)
  call HessVec_With(AM_E,RA,HE,.true.)
  HR(:,:) = HR(:,:)+merge(HX-HE,Zero,IsA)
  call mma_deallocate(RA)
  call mma_deallocate(HX)
  call mma_deallocate(HE)
end subroutine SO_HessVec_Mixed

!> E^(2)(T) of Eq. (9) for fixed densities: E0 + sum_rk T_rk [2 A_rk + sum_sl G^kl_rs T_sl]
function SO_E2_Orbital(T) result(E2)
  real(kind=wp), intent(in) :: T(nOrbT,nOrbT)
  real(kind=wp) :: E2
  real(kind=wp), allocatable :: S(:,:)
  call mma_allocate(S,nOrbT,nOrbT,Label='S')
  call SO_GContract(T,S)
  E2 = E_Cur+sum(T(:,:)*(Two*AM(:,:)+S(:,:)))
  call mma_deallocate(S)
end function SO_E2_Orbital

!> Second-order active-space Hamiltonian for U = 1 + T, Eqs. (22)-(24):
!> core energy Ec2 (with the nuclear repulsion), one-electron Fc2(t,u)
!> and two-electron G2(t,u,v,w) = (tu|vw)^(2), active indices
subroutine SO_Second_Order(Tm,Ec2,Fc2,G2)
  real(kind=wp), intent(in) :: Tm(nOrbT,nOrbT)
  real(kind=wp), intent(out) :: Ec2, Fc2(nAct,nAct), G2(nAct,nAct,nAct,nAct)
  integer(kind=iwp) :: i, ig, j, jg, k, t, tg, u, ug, v, vg, w
  real(kind=wp), allocatable :: Lm(:,:), Ta(:,:), Ua(:,:), Um(:,:), Wa(:,:), X(:,:,:,:), Xa(:,:)
  call Need_All_Pairs('SO_Second_Order')

  call mma_allocate(Um,nOrbT,nOrbT,Label='Um')
  call mma_allocate(Lm,nOrbT,nOrbT,Label='Lm')
  call mma_allocate(X,nAct,nAct,nAct,nAct,Label='X')
  call mma_allocate(Ta,nOrbT,nAct,Label='Ta')
  call mma_allocate(Ua,nOrbT,nAct,Label='Ua')
  call mma_allocate(Wa,nOrbT,nAct,Label='Wa')
  call mma_allocate(Xa,nAct,nAct,Label='Xa')
  Um(:,:) = Tm(:,:)
  do k=1,nOrbT
    Um(k,k) = Um(k,k)+One
  end do
  do t=1,nAct
    Ta(:,t) = Tm(:,Act(t))
    Ua(:,t) = Um(:,Act(t))
  end do

  ! Eq. (22): Ec2 = Ec + 4 sum_i [F^c T]_ii + 2 sum_ij [T^T (F^c delta_ij + L^ij) T]_ij
  Ec2 = E_Core
  do ig=1,nOcc
    i = Occ(ig)
    if (Typ(i) > Typ_Inact) cycle
    Ec2 = Ec2+Four*dot_product(FI(i,:),Tm(:,i))
    do jg=1,nOcc
      j = Occ(jg)
      if (Typ(j) > Typ_Inact) cycle
      Lm(:,:) = Four*KM(:,:,ig,jg)-transpose(KM(:,:,ig,jg))-JM(:,:,ig,jg)
      if (i == j) Lm(:,:) = Lm(:,:)+FI(:,:)
      ! [T^T Lm T]_ij = Tm(:,i)^T Lm Tm(:,j)
      Ec2 = Ec2+Two*xAy(Tm(:,i),Lm,Tm(:,j))
    end do
  end do

  ! Eq. (23)
  do t=1,nAct
    tg = OccOf(Act(t))
    do u=1,nAct
      ug = OccOf(Act(u))
      Fc2(t,u) = xAy(Um(:,Act(t)),FI,Um(:,Act(u)))
      do ig=1,nOcc
        i = Occ(ig)
        if (Typ(i) > Typ_Inact) cycle
        Fc2(t,u) = Fc2(t,u)+Two*(xAy(Um(:,i),JM(:,:,tg,ug),Um(:,i))-JM(i,i,tg,ug)) &
                   -(xAy(Um(:,i),KM(:,:,tg,ug),Um(:,i))-KM(i,i,tg,ug))
        ! (T^T L^ui Tm)_ti + (T^T L^ti Tm)_ui
        Lm(:,:) = Four*KM(:,:,ug,ig)-transpose(KM(:,:,ug,ig))-JM(:,:,ug,ig)
        Fc2(t,u) = Fc2(t,u)+xAy(Tm(:,Act(t)),Lm,Tm(:,i))
        Lm(:,:) = Four*KM(:,:,tg,ig)-transpose(KM(:,:,tg,ig))-JM(:,:,tg,ig)
        Fc2(t,u) = Fc2(t,u)+xAy(Tm(:,Act(u)),Lm,Tm(:,i))
      end do
    end do
  end do

  ! Eq. (24)
  do t=1,nAct
    tg = OccOf(Act(t))
    do v=1,nAct
      vg = OccOf(Act(v))
      ! X(t,u,v,w) = (T^T K^tv Tm)_uw, active columns of T only
      call DGEMM_('N','N',nOrbT,nAct,nOrbT,One,KM(:,:,tg,vg),nOrbT,Ta,nOrbT,Zero,Wa,nOrbT)
      call DGEMM_('T','N',nAct,nAct,nOrbT,One,Ta,nOrbT,Wa,nOrbT,Zero,Xa,nAct)
      X(t,:,v,:) = Xa(:,:)
    end do
  end do
  ! G2 = -(tu|vw) + (U^T J^vw Um)_tu + (U^T J^tu Um)_vw, then the K terms
  call Fix_J_Terms()
  do t=1,nAct
    do u=1,nAct
      do v=1,nAct
        do w=1,nAct
          G2(t,u,v,w) = G2(t,u,v,w)+X(t,u,v,w)+X(u,t,v,w)+X(t,u,w,v)+X(u,t,w,v)
        end do
      end do
    end do
  end do
  call mma_deallocate(Um)
  call mma_deallocate(Lm)
  call mma_deallocate(X)
  call mma_deallocate(Ta)
  call mma_deallocate(Ua)
  call mma_deallocate(Wa)
  call mma_deallocate(Xa)

  contains

  !> G2 = -(tu|vw) + (U^T J^vw Um)_tu + (U^T J^tu Um)_vw
  subroutine Fix_J_Terms()
    integer(kind=iwp) :: a, b, c, d
    real(kind=wp), allocatable :: UJU(:,:,:,:)
    call mma_allocate(UJU,nAct,nAct,nAct,nAct,Label='UJU')
    do c=1,nAct
      do d=1,nAct
        call DGEMM_('N','N',nOrbT,nAct,nOrbT,One,JM(:,:,OccOf(Act(c)),OccOf(Act(d))),nOrbT,Ua,nOrbT,Zero,Wa,nOrbT)
        call DGEMM_('T','N',nAct,nAct,nOrbT,One,Ua,nOrbT,Wa,nOrbT,Zero,Xa,nAct)
        UJU(:,:,c,d) = Xa(:,:)
      end do
    end do
    do a=1,nAct
      do b=1,nAct
        do c=1,nAct
          do d=1,nAct
            G2(a,b,c,d) = -JM(Act(a),Act(b),OccOf(Act(c)),OccOf(Act(d)))+UJU(a,b,c,d)+UJU(c,d,a,b)
          end do
        end do
      end do
    end do
    call mma_deallocate(UJU)
  end subroutine Fix_J_Terms

end subroutine SO_Second_Order

!> x^T A y for nOrbT x nOrbT A (a scalar function: no array-valued function
!> result or matrix-vector temporary)
function xAy(x,A,y) result(Res)
  real(kind=wp), intent(in) :: x(nOrbT), A(nOrbT,nOrbT), y(nOrbT)
  real(kind=wp) :: Res
  integer(kind=iwp) :: j
  Res = Zero
  do j=1,nOrbT
    Res = Res+y(j)*dot_product(x(:),A(:,j))
  end do
end function xAy

!> E^(2)(T) from the second-order active-space Hamiltonian, Eq. (25)
function SO_E2_Integrals(T) result(E2)
  real(kind=wp), intent(in) :: T(nOrbT,nOrbT)
  real(kind=wp) :: E2
  real(kind=wp) :: Ec2
  real(kind=wp), allocatable :: Fc2(:,:), G2(:,:,:,:)
  call mma_allocate(Fc2,nAct,nAct,Label='Fc2')
  call mma_allocate(G2,nAct,nAct,nAct,nAct,Label='G2')
  call SO_Second_Order(T,Ec2,Fc2,G2)
  E2 = Ec2+sum(Fc2(:,:)*Dact(1:nAct,1:nAct))+Half*sum(G2(:,:,:,:)*Gam(1:nAct,1:nAct,1:nAct,1:nAct))
  call mma_deallocate(Fc2)
  call mma_deallocate(G2)
end function SO_E2_Integrals

!> Gradient at U = 1 + T for the current densities: B = A + S(T),
!> At = U^T B, G = 2 (At - At^T) (Eq. 35)
subroutine SO_Gradient_T(Um,G,At)
  real(kind=wp), intent(in) :: Um(nOrbT,nOrbT)
  real(kind=wp), intent(out) :: G(nOrbT,nOrbT), At(nOrbT,nOrbT)
  integer(kind=iwp) :: k
  real(kind=wp), allocatable :: Bm(:,:), Tm(:,:)
  call mma_allocate(Tm,nOrbT,nOrbT,Label='Tm')
  call mma_allocate(Bm,nOrbT,nOrbT,Label='Bm')
  Tm(:,:) = Um(:,:)
  do k=1,nOrbT
    Tm(k,k) = Tm(k,k)-One
  end do
  call SO_GContract(Tm,Bm)
  Bm(:,:) = Bm(:,:)+AM(:,:)
  call SO_SymGemm('BB','T','N',One,Um,Bm,Zero,At)
  G(:,:) = Two*(At(:,:)-transpose(At(:,:)))
  call mma_deallocate(Tm)
  call mma_deallocate(Bm)
end subroutine SO_Gradient_T

!> Hessian times R at U (At from SO_Gradient_T):
!> Y = At R^T + R^T At + 2 U^T S(U R),  HR = Y - Y^T
subroutine SO_HessVec_T(Um,At,R,HR)
  real(kind=wp), intent(in) :: Um(nOrbT,nOrbT), At(nOrbT,nOrbT), R(nOrbT,nOrbT)
  real(kind=wp), intent(out) :: HR(nOrbT,nOrbT)
  real(kind=wp), allocatable :: Sx(:,:), X(:,:), Y(:,:)
  call mma_allocate(X,nOrbT,nOrbT,Label='X')
  call mma_allocate(Sx,nOrbT,nOrbT,Label='Sx')
  call mma_allocate(Y,nOrbT,nOrbT,Label='Y')
  call SO_SymGemm('BB','N','N',One,Um,R,Zero,X)
  call SO_GContract(X,Sx)
  call SO_SymGemm('BB','T','N',Two,Um,Sx,Zero,Y)
  call SO_SymGemm('BB','N','T',One,At,R,One,Y)
  call SO_SymGemm('BB','T','N',One,R,At,One,Y)
  HR(:,:) = Y(:,:)-transpose(Y(:,:))
  call mma_deallocate(X)
  call mma_deallocate(Sx)
  call mma_deallocate(Y)
end subroutine SO_HessVec_T

!> The second-order active-space Hamiltonian in the formats of the CI
!> solvers of RASSCF: h1 packed triangle (global active index) with the
!> core energy spread over the diagonal (E_core/N_el, as SGFCIN), g2 =
!> TUVX packed (tu,vx), and the core energy
subroutine SO_Pack_H2(Tm,nEl,h1,g2,Ec2)
  real(kind=wp), intent(in) :: Tm(nOrbT,nOrbT)
  integer(kind=iwp), intent(in) :: nEl
  real(kind=wp), intent(out) :: h1(nTri_Elem(nAct)), g2(nTri_Elem(nTri_Elem(nAct))), Ec2
  real(kind=wp), allocatable :: Fc2(:,:), G2f(:,:,:,:)
  call mma_allocate(Fc2,nAct,nAct,Label='Fc2')
  call mma_allocate(G2f,nAct,nAct,nAct,nAct,Label='G2f')
  call SO_Second_Order(Tm,Ec2,Fc2,G2f)
  call Pack_Active(Fc2,G2f,Ec2,nEl,h1,g2)
  call mma_deallocate(Fc2)
  call mma_deallocate(G2f)
end subroutine SO_Pack_H2

!> An active-space Hamiltonian in the formats of the CI solvers: h1 =
!> symmetrized Fc packed (global active index) with Ec/nEl on the diagonal,
!> g2 = Gf packed (tu,vx) (Gf with the permutation symmetry of (tu|vx))
subroutine Pack_Active(Fc,Gf,Ec,nEl,h1,g2)
  real(kind=wp), intent(in) :: Fc(nAct,nAct), Gf(nAct,nAct,nAct,nAct), Ec
  integer(kind=iwp), intent(in) :: nEl
  real(kind=wp), intent(out) :: h1(nTri_Elem(nAct)), g2(nTri_Elem(nTri_Elem(nAct)))
  integer(kind=iwp) :: t, u, v, x
  do t=1,nAct
    do u=1,t
      h1(iTri(t,u)) = Half*(Fc(t,u)+Fc(u,t))
    end do
    if (nEl > 0) h1(iTri(t,t)) = h1(iTri(t,t))+Ec/real(nEl,kind=wp)
  end do
  do t=1,nAct
    do u=1,t
      do v=1,nAct
        do x=1,v
          if (iTri(v,x) > iTri(t,u)) cycle
          g2(iTri(iTri(t,u),iTri(v,x))) = Gf(t,u,v,x)
        end do
      end do
    end do
  end do
end subroutine Pack_Active

!> Rotate the orbitals of the stored integrals: C <- C Um, with Um
!> mixing occupied orbitals only among themselves (Um(occ,sec) = 0), so
!> that J^kl and K^kl stay complete (Eq. 27); then FI, FA, A, energy
subroutine SO_Rotate_Integrals(Um)
  real(kind=wp), intent(in) :: Um(nOrbT,nOrbT)
  integer(kind=iwp) :: i, kg, lg
  real(kind=wp), allocatable :: Tmp4(:,:,:,:), Uo(:,:), Wm(:,:)
  call Need_All_Pairs('SO_Rotate_Integrals')
  call mma_allocate(Uo,nOcc,nOcc,Label='Uo')
  call mma_allocate(Wm,nOrbT,nOrbT,Label='Wm')
  call mma_allocate(Tmp4,nOrbT,nOrbT,nOcc,nOcc,Label='Tmp4')
  do kg=1,nOcc
    do lg=1,nOcc
      Uo(kg,lg) = Um(Occ(kg),Occ(lg))
    end do
  end do
  ! r, s indices: J' = U^T J U for every (k,l)
  do kg=1,nOcc
    do lg=1,nOcc
      call SO_SymGemm('FB','N','N',One,JM(:,:,kg,lg),Um,Zero,Wm)
      call SO_SymGemm('BF','T','N',One,Um,Wm,Zero,JM(:,:,kg,lg))
      call SO_SymGemm('FB','N','N',One,KM(:,:,kg,lg),Um,Zero,Wm)
      call SO_SymGemm('BF','T','N',One,Um,Wm,Zero,KM(:,:,kg,lg))
    end do
  end do
  ! k, l indices: X'(:,k,l) = sum_mn U_mk U_nl X(:,m,n), as two DGEMMs
  call Rot_Occ(JM)
  call Rot_Occ(KM)
  call SO_SymGemm('BB','N','N',One,H,Um,Zero,Wm)
  call SO_SymGemm('BB','T','N',One,Um,Wm,Zero,H)
  FI(:,:) = H(:,:)
  do kg=1,nOcc
    i = Occ(kg)
    if (Typ(i) <= Typ_Inact) FI(:,:) = FI(:,:)+Two*JM(:,:,kg,kg)-KM(:,:,kg,kg)
  end do
  call SO_Derived()
  call mma_deallocate(Uo)
  call mma_deallocate(Wm)
  call mma_deallocate(Tmp4)

  contains

  subroutine Rot_Occ(X)
    real(kind=wp), intent(inout) :: X(nOrbT,nOrbT,nOcc,nOcc)
    integer(kind=iwp) :: lg, n2
    n2 = nOrbT**2
    ! Tmp4(:,m,l) = sum_n X(:,m,n) U_nl
    call DGEMM_('N','N',n2*nOcc,nOcc,nOcc,One,X,n2*nOcc,Uo,nOcc,Zero,Tmp4,n2*nOcc)
    ! X(:,k,l) = sum_m Tmp4(:,m,l) U_mk; the slabs (:,:,:,lg) are passed whole:
    ! DGEMM_ reads and writes n2*nOcc elements, and a section (:,:,1,lg)
    ! covers only n2 of them (a compiler may pass it as a copy of that size)
    do lg=1,nOcc
      call DGEMM_('N','N',n2,nOcc,nOcc,One,Tmp4(:,:,:,lg),n2,Uo,nOcc,Zero,X(:,:,:,lg),n2)
    end do
  end subroutine Rot_Occ

end subroutine SO_Rotate_Integrals

!> Can the dense second-order code handle this calculation? (CASSCF only;
!> Cholesky with symmetry stops in the transformation of transform_util)
function SO_Supported(Why) result(Res)
  ! CASSCF (SO_Space_Reason), the energy model (SO_Model_Reason) and a CI
  ! solver whose states are RASSCF's own CI vectors: other solvers (DMRG,
  ! Dice, NECI, ...) are not
  ! tested with the second-order steps, whose cost per macro iteration
  ! (WMK: one full solve per micro-iteration) is not known.
  ! Why (optional out): the reason, blank if supported (printed with the
  ! optimization specifications, WMK_Print_Settings)
  use RAS_Solver, only: Solver_Has_CI_Vectors
  character(len=*), intent(out), optional :: Why
  logical(kind=iwp) :: Res
  character(len=40) :: Model, Reason
  ! RAS/GAS spaces first; a reason of the energy model takes precedence
  Reason = SO_Space_Reason()
  Model = SO_Model_Reason(Strict=.true.)
  if (Model /= '') Reason = Model
  if (.not. Solver_Has_CI_Vectors()) Reason = 'CI solver without CI vectors'
  Res = (Reason == '')
  if (present(Why)) Why = Reason
end function SO_Supported

!> Why the second-order energy model E(h, (pq|rs), D, P) does not describe
!> this calculation (blank if it does), for SO_Supported and the S-GEK step:
!> anything that adds orbital-dependent terms to the Hamiltonian of SGFCIN
!> (a self-consistent reaction field, ESPF with Tinker, CAS-DFT, orbital-free
!> embedding) or a CASVB wave function. RAS/GAS spaces are not a limit of the
!> model (the S-GEK step covers them); SO_Space_Reason reports them for
!> SO_Supported. Fixed one-electron terms are covered: a potential embedding
!> (EMBEdding of SEWARD, FDE builds) and a static ESPF potential are part of
!> OneHam and PotNuc (written by SEWARD and the ESPF module); a reaction
!> field of a previous run (RFpert) is taken from SGFCIN (SO_Keep_Fixed,
!> before the orbital step; without it the reason stays). ESPF with Tinker
!> is not covered: with QM/MM coupling (DynExtPot) the MM potential follows
!> the QM multipoles and SGFCIN adds it in every iteration; static Tinker
!> runs are refused too (not tested). With Strict = .true.
!> (SO_Supported: the second-order optimizers are not tested with fixed terms)
!> these are reported too ('reaction field', 'ESPF', 'embedding'), as before
function SO_Model_Reason(Strict) result(Reason)
  use rctfld_module, only: lRF
  use OFEmbed, only: Do_OFemb
  use casvb_global, only: ifvb
  use espf_global, only: DoTinker, lESPFDataRead
  logical(kind=iwp), intent(in), optional :: Strict
  character(len=40) :: Reason
  integer(kind=iwp) :: iEmb
  logical(kind=iwp) :: All_Terms, Do_ESPF, Found
  call DecideOnESPF(Do_ESPF)
  All_Terms = .false.
  if (present(Strict)) All_Terms = Strict
  ! embedding potential (FDE builds): the runfile flag read by RASSCF
  iEmb = 0
  if (All_Terms) then
    call Qpg_iScalar('embpot',Found)
    if (Found) call Get_iScalar('embpot',iEmb)
  end if
  Reason = ''
  if (lRF .or. RFpert) then
    if (All_Terms .or. (.not. RFpert) .or. (.not. allocated(H_Fixed))) Reason = 'reaction field'
  end if
  if (Do_ESPF) then
    if (All_Terms .or. (.not. lESPFDataRead)) then
      Reason = 'ESPF'
    else if (DoTinker) then
      Reason = 'ESPF with Tinker'
    end if
  end if
  if (KSDFT(1:3) /= 'SCF') Reason = 'CAS-DFT'
  if (Do_OFemb .or. (iEmb == 1)) Reason = 'embedding'
  if (ifvb /= 0) Reason = 'CASVB'
end function SO_Model_Reason

!> 'RAS/GAS spaces' for a RAS or GAS calculation (blank for CASSCF): the
!> second-order steps (SO_Supported) have no rotations between active
!> orbitals of different spaces
function SO_Space_Reason() result(Reason)
  use CI_Input, only: iDoGas, NRS1, NRS3
  character(len=40) :: Reason
  Reason = ''
  if (iDoGas .or. any(NRS1(1:nSym) > 0) .or. any(NRS3(1:nSym) > 0)) Reason = 'RAS/GAS spaces'
end function SO_Space_Reason

!> C = alpha op(A) op(B) + beta C for matrices over the global orbital
!> index with irrep blocks: Mode 'BB' both block diagonal (C too), 'FB'
!> B block diagonal (C(:,s) = op(A)(:,s) op(B)(s,s)), 'BF' A block
!> diagonal (C(r,:) = op(A)(r,r) op(B)(r,:))
subroutine SO_SymGemm(Mode,tA,tB,Alpha,A,B,Beta,C)
  character(len=2), intent(in) :: Mode
  character, intent(in) :: tA, tB
  real(kind=wp), intent(in) :: Alpha, A(nOrbT,nOrbT), B(nOrbT,nOrbT), Beta
  real(kind=wp), intent(inout) :: C(nOrbT,nOrbT)
  integer(kind=iwp) :: iS, n, o
  if ((Mode == 'BB') .and. (Beta == Zero)) C(:,:) = Zero
  do iS=1,nSymB
    n = nOrbB(iS)
    o = iOffB(iS)
    if (n == 0) cycle
    select case (Mode)
      case ('BB')
        call DGEMM_(tA,tB,n,n,n,Alpha,A(o+1,o+1),nOrbT,B(o+1,o+1),nOrbT,Beta,C(o+1,o+1),nOrbT)
      case ('FB')
        ! op(A)(:,s): columns s of A, or rows s of A transposed
        if (tA == 'N') then
          call DGEMM_(tA,tB,nOrbT,n,n,Alpha,A(1,o+1),nOrbT,B(o+1,o+1),nOrbT,Beta,C(1,o+1),nOrbT)
        else
          call DGEMM_(tA,tB,nOrbT,n,n,Alpha,A(o+1,1),nOrbT,B(o+1,o+1),nOrbT,Beta,C(1,o+1),nOrbT)
        end if
      case ('BF')
        if (tB == 'N') then
          call DGEMM_(tA,tB,n,nOrbT,n,Alpha,A(o+1,o+1),nOrbT,B(o+1,1),nOrbT,Beta,C(o+1,1),nOrbT)
        else
          call DGEMM_(tA,tB,n,nOrbT,n,Alpha,A(o+1,o+1),nOrbT,B(1,o+1),nOrbT,Beta,C(o+1,1),nOrbT)
        end if
      case default
        call Abend()
    end select
  end do
end subroutine SO_SymGemm

!> Memory (number of reals) of the second-order quantities for the orbital
!> spaces of RASSCF: J, K and G operators for all occupied pairs (WMK, and the
!> copy in SO_Rotate_Integrals) or the active pairs only (compact mode, SO-SCI),
!> the nOrbT^2 matrices, and the integrals kept by SO_Transform
function SO_Memory_Need(Compact_Mode) result(nNeed)
  logical(kind=iwp), intent(in) :: Compact_Mode
  integer(kind=iwp) :: nNeed
  integer(kind=iwp) :: nO, nS
  nNeed = SO_Integrals_Need()
  nO = sum(nOrbSO(1:nSym))
  if (Compact_Mode) then
    nS = sum(nAsh(1:nSym))
    nNeed = nNeed+3*(nO*nS)**2
  else
    nS = sum(nOccSO(1:nSym))
    nNeed = nNeed+4*(nO*nS)**2
  end if
  ! H, FI, FA, A, the effective model and work matrices
  nNeed = nNeed+10*nO**2
end function SO_Memory_Need

!> Stop in a routine that needs the integrals of all occupied pairs when only
!> those of the active pairs are stored (compact mode of SO-SCI)
subroutine Need_All_Pairs(Routine)
  character(len=*), intent(in) :: Routine
  if (Compact) call SysAbendMsg(Routine,'needs the integrals of all occupied pairs,', &
                                'not available in the compact mode of SO-SCI')
end subroutine Need_All_Pairs

!> Stop in a routine that needs integrals the point mode does not form (SO_Orbitals_Point)
subroutine Point_Guard(Routine)
  character(len=*), intent(in) :: Routine
  if (Point_Mode) call SysAbendMsg(Routine,'needs integrals that the point mode of the S-GEK step does not form', &
                                   '(SO_Orbitals_Point)')
end subroutine Point_Guard

!> Free the integrals and the quantities derived from them
subroutine Free_Integrals()
  call mma_deallocate(JM,safe='*')
  call mma_deallocate(KM,safe='*')
  call mma_deallocate(H,safe='*')
  call mma_deallocate(FI,safe='*')
  call mma_deallocate(FA,safe='*')
  call mma_deallocate(AM,safe='*')
  call mma_deallocate(GOp,safe='*')
  call mma_deallocate(CMO_Cur,safe='*')
end subroutine Free_Integrals

subroutine SO_Dense_Free()
  if (allocated(Occ)) then
    call mma_deallocate(Occ)
    call mma_deallocate(Act)
    call mma_deallocate(OccOf)
    call mma_deallocate(ActOf)
    call mma_deallocate(SymOf)
    call mma_deallocate(Typ)
  end if
  if (allocated(Dact)) then
    call mma_deallocate(Dact)
    call mma_deallocate(Gam)
  end if
  call Free_Integrals()
  call mma_deallocate(AM_E,safe='*')
  call mma_deallocate(F_E,safe='*')
  nOrbT = 0
  nOcc = 0
  nAct = 0
  Compact = .false.
  Point_Mode = .false.
end subroutine SO_Dense_Free

end module SO_Dense
