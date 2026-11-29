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
!   XVec_Lu(8)  optional: read the X-half-transformed vectors from these units instead of
!         transforming (written earlier by an Ext_Vec with the same X); the caller owns the units
!         and is responsible for their validity (same X, same Cholesky vectors).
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
! JK2_Pairs_Diag (t = u); JK2_Pairs_All (also sym(t) /= sym(u), for SO-SCI) is reserved and
! returns Fock_ErrInput. Ext%iU0(iS) (default 0 = all) restricts the pairs to u = iU0+1..nA
! (t from 1; A holds the orbitals 1..nA): consecutive u ranges give consecutive slices of the
! records of all u, so a caller can split a large set over several calls. Memory: Res
! (Fock_Extra_Size) plus the accumulators (Fock_Extra_Work) of all JK2 extras may take at most
! Fock_JK2_MemFrac of the free memory (else Fock_ErrMem with a message); callers that batch size
! their calls with the same two queries and fraction. J^ut = J^tu, K^ut(p,q) = K^tu(q,p) are not stored. Layout of Res (one
! record per pair, J blocks then K blocks per irrep of p; general enough for JK2_Pairs_All):
! module Cho_JK2. Known gap: nSym > 1 is implemented but untested (MCLR with Cholesky is C1 only);
! the symmetry test is owed by the first user with nSym > 1 (SO-SCI: C1 vs C2v, equal results).
!
! Backends (chosen by Fock_Backend from Opt%Backend): LK (Fock_Build_LK, module
! Fock_Build_LK_Mod), full and reduced Cholesky (P3), conventional (P4); direct is reserved.
! Backends not implemented yet return Fock_ErrInput. The LK backend supports the extras
! Ext_IntPWXY (one) and Ext_IntJK2 (any number); it does not yet support the other extras, SymK, Sym /= 1 or non-symmetric
! densities (next steps of P1) and returns Fock_ErrInput for them.
!
! Record layout of the half-transformed vectors (Ext_Vec and XVec_Lu share it): unit Lu(jSym)
! holds, for every Cholesky vector J of symmetry jSym in the order of the vector file, and for
! each irrep iS with b in iS, the block L(k,b,J), k = 1..nP(Mul(iS,jSym)), b = 1..nBas(iS),
! k fastest (the layout of the active vectors on LuAChoVec in MCLR today).
!***********************************************************************

module Fock_Builder

use Fock_Types, only: DSBA_REC, DSBA_TRI, Ext_IntJK2, Ext_IntPWXY, Ext_IntTUVX, Ext_Q, Ext_Vec, Fock_Auto, Fock_ChoFull, &
                      Fock_ChoLK, Fock_ChoRed, Fock_Conv, Fock_Dens, Fock_Dens_Set, Fock_Direct, Fock_ErrInput, Fock_ErrIO, &
                      Fock_ErrMem, Fock_Extra, Fock_Extra_Size, Fock_Extra_Work, Fock_JK2_MemFrac, Fock_nThreads, Fock_OK, &
                      Fock_Opt, JK2_Pairs_All, JK2_Pairs_Diag, JK2_Pairs_Lower
use Fock_Build_LK_Mod, only: Fock_Build_LK
use Data_Structures, only: DSBA_Type
use Constants, only: Zero, One
use Definitions, only: wp, iwp, u6

implicit none
private

public :: Ext_IntJK2, Ext_IntPWXY, Ext_IntTUVX, Ext_Q, Ext_Vec, Fock_Auto, Fock_Build, Fock_Build_JK, Fock_Build_JK_Spin, &
          Fock_ChoFull, Fock_ChoLK, Fock_ChoRed, Fock_Conv, Fock_Dens, Fock_Dens_Set, Fock_Direct, Fock_ErrInput, Fock_ErrIO, &
          Fock_ErrMem, Fock_Extra, Fock_Extra_Size, Fock_Extra_Work, Fock_JK2_MemFrac, Fock_nThreads, Fock_OK, Fock_Opt, &
          JK2_Pairs_All, JK2_Pairs_Diag, JK2_Pairs_Lower

contains

!***********************************************************************
subroutine Fock_Build(rc,Dens,F,cJ,cK,Opt,Ext,SymK)
! The entry point; see the module header for the definition of F(m) and all layouts.
!   rc      (out)    Fock_OK or an error code
!   Dens    (in)     the densities, nDen = size(Dens)
!   F       (inout)  the outputs, nOut = size(F), incremented
!   cJ, cK  (in)     coefficients (nOut,nDen)
!   Opt     (in)     options (backend, LK screening, threads, memory, timing)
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

  rc = Fock_ErrInput
  nDen = size(Dens)
  nOut = size(F)
  if ((size(cJ,1) /= nOut) .or. (size(cJ,2) /= nDen) .or. (size(cK,1) /= nOut) .or. (size(cK,2) /= nDen)) then
    write(u6,*) 'Fock_Build: cJ/cK must be nOut x nDen = ',nOut,' x ',nDen
    return
  end if
  if (present(SymK)) then
    if (size(SymK) /= nOut) then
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
    do i=1,size(Ext)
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
        if (size(Ext(i)%Res) /= nRes) then
          write(u6,*) 'Fock_Build: extra ',i,': size(Res) /= Fock_Extra_Size = ',nRes
          return
        end if
      end if
    end do
  end if

  Backend = Fock_Backend(Opt)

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
      ! not yet in the LK backend (next steps of P1)
      if (present(Ext)) then
        ! for now at most one (pw|xy) and any number of JK2 extras, each with A (nA x nBas) and
        ! P (nBas x >= iP0+nP; iP0 = 0 for (pw|xy))
        if ((count(Ext(:)%Kind == Ext_IntPWXY) > 1) .or. any((Ext(:)%Kind /= Ext_IntPWXY) .and. (Ext(:)%Kind /= Ext_IntJK2))) &
          then
          write(u6,*) 'Fock_Build: the LK backend supports only one Ext_IntPWXY and Ext_IntJK2 extras, for now'
          return
        end if
        do i=1,size(Ext)
          if (.not. (associated(Ext(i)%A) .and. associated(Ext(i)%P))) then
            write(u6,*) 'Fock_Build: extra ',i,' needs the orbital sets A and P'
            return
          end if
          if ((Ext(i)%Kind == Ext_IntPWXY) .and. (any(Ext(i)%iP0(:) /= 0) .or. any(Ext(i)%iU0(:) /= 0))) then
            write(u6,*) 'Fock_Build: Ext_IntPWXY does not use iP0 or iU0'
            return
          end if
          do m=1,Ext(i)%A%nSym
            if ((Ext(i)%nA(m) > 0) .and. (size(Ext(i)%A%SB(m)%A2,1) /= Ext(i)%nA(m))) then
              write(u6,*) 'Fock_Build: extra ',i,': A must be nA x nBas, irrep ',m
              return
            end if
            if ((Ext(i)%nP(m) > 0) .and. (size(Ext(i)%P%SB(m)%A2,2) < Ext(i)%iP0(m)+Ext(i)%nP(m))) then
              write(u6,*) 'Fock_Build: extra ',i,': P must be nBas x (>= iP0+nP), irrep ',m
              return
            end if
          end do
        end do
      end if
      if (present(SymK)) then
        if (any(SymK)) then
          write(u6,*) 'Fock_Build: SymK is not supported by the LK backend yet'
          return
        end if
      end if
      do i=1,nDen
        if ((Dens(i)%Sym /= 1) .or. associated(Dens(i)%Y)) then
          write(u6,*) 'Fock_Build: density ',i,': Sym /= 1 or non-symmetric densities are not supported by the LK backend yet'
          return
        end if
      end do
      do m=1,nOut
        if (F(m)%iCase /= DSBA_TRI) then
          write(u6,*) 'Fock_Build: output ',m,' must be in TRI storage for the LK backend (for now)'
          return
        end if
      end do
      call Fock_Build_LK(rc,Dens,F,cJ,cK,Opt,Ext)
    case default
      ! the backends are added phase by phase (LK in P1, full/reduced Cholesky in P3,
      ! conventional in P4); none is implemented yet
      write(u6,*) 'Fock_Build: backend ',Backend,' not implemented yet'
      rc = Fock_ErrInput
  end select

end subroutine Fock_Build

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
