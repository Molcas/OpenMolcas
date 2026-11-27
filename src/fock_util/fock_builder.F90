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
!   UHF (Da, Db):    cJ = |1 1|,  cK = |-1  0|      F(1) = F_alpha, F(2) = F_beta;
!                         |1 1|        | 0 -1|      add F(3) = K[Da], F(4) = K[Db] with cJ = 0,
!                                                   cK = +1 if the separate exchange is wanted
!                                                   (sign as stored in SCF's KLT).
!   CASSCF (DI, DA): cJ = |1 0|,  cK = |-1/2   0 |  F(1) = FI, F(2) = FA
!                         |0 1|        |  0  -1/2|
!
! Densities (type Fock_Dens, filled only by Fock_Dens_Set):
!   Sym   irrep of D (Sym /= 1: e.g. a kappa-rotated density). J[D] = 0 for Sym /= 1.
!   DAO   AO density. 'TRI' (lower triangle per irrep, off-diagonal elements doubled) if the
!         density is symmetric (Y absent) with Sym = 1, else 'REC' with SB(iS) the block
!         a in iS, b in Mul(iS,Sym) (nBas(iS) x nBas(Mul(iS,Sym))).
!   X, Y  LK factor orbitals: D(a,b) = sum_k X(k,a) Y(k,b); X%SB(iS)%A2(nX(iS),nBas(iS)),
!         Y%SB(iS)%A2(nX(iS),nBas(Mul(iS,Sym))). Y absent: Y = X (symmetric density).
!         Contract: DAO = X^T Y (with the 'TRI' doubling); checked under _DEBUGPRINT_.
!   XVec_Lu(8)  optional: read the X-half-transformed vectors from these units instead of
!         transforming (written earlier by an Ext_Vec with the same X); the caller owns the units
!         and is responsible for their validity (same X, same Cholesky vectors).
! Required members per backend: DAO always; X (and Y for a non-symmetric density) only for
! the LK exchange (backend Fock_ChoLK, density with a nonzero cK column). J-only densities and
! the full/reduced Cholesky and conventional backends need only DAO.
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
! Backends (chosen by Fock_Backend from Opt%Backend): LK (P1), full and reduced Cholesky (P3),
! conventional (P4); direct is reserved. Backends not implemented yet return Fock_ErrInput.
!
! Record layout of the half-transformed vectors (Ext_Vec and XVec_Lu share it): unit Lu(jSym)
! holds, for every Cholesky vector J of symmetry jSym in the order of the vector file, and for
! each irrep iS with b in iS, the block L(k,b,J), k = 1..nP(Mul(iS,jSym)), b = 1..nBas(iS),
! k fastest (the layout of the active vectors on LuAChoVec in MCLR today).
!***********************************************************************

module Fock_Builder

use Data_Structures, only: DSBA_Type
use Symmetry_Info, only: Mul
use Constants, only: One, Zero
use Definitions, only: wp, iwp, u6

implicit none
private

! return codes
integer(kind=iwp), parameter :: Fock_OK = 0, Fock_ErrInput = 1, Fock_ErrMem = 2, Fock_ErrIO = 3
! backends
integer(kind=iwp), parameter :: Fock_Auto = 0, Fock_Conv = 1, Fock_ChoFull = 2, Fock_ChoRed = 3, Fock_ChoLK = 4, &
                                Fock_Direct = 5
! kinds of extras
integer(kind=iwp), parameter :: Ext_IntPWXY = 1, Ext_IntTUVX = 2, Ext_Q = 3, Ext_Vec = 4
! storage cases of DSBA_Type (iCase set by Allocate_DSBA)
integer(kind=iwp), parameter :: DSBA_REC = 1, DSBA_TRI = 2

! one density; see the module header for the meaning and layout of each member
type Fock_Dens
  integer(kind=iwp) :: Sym = 1                    ! irrep of the density
  type(DSBA_Type), pointer :: DAO => null()       ! AO density
  type(DSBA_Type), pointer :: X => null()         ! LK factor orbitals, first index
  type(DSBA_Type), pointer :: Y => null()         ! LK factor orbitals, second index (null: Y = X)
  integer(kind=iwp) :: nX(8) = 0                  ! number of factor orbitals per irrep
  integer(kind=iwp) :: XVec_Lu(8) = -1            ! units of stored X-half-transformed vectors (-1: off)
end type Fock_Dens

! options
type Fock_Opt
  integer(kind=iwp) :: Backend = Fock_Auto        ! Fock_Auto, Fock_Conv, Fock_ChoFull, Fock_ChoRed, Fock_ChoLK
  integer(kind=iwp) :: nScreen = -1               ! LK screening: shells per orbital (< 0: Cholesky default)
  real(kind=wp) :: dmpk = -One                    ! LK damping (< 0: default)
  real(kind=wp) :: dFmat = -One                   ! LK Fock-matrix threshold (< 0: default)
  integer(kind=iwp) :: nThr = 0                   ! threads (0: Fock_nThreads())
  integer(kind=iwp) :: MaxMem = 0                 ! memory in words (0: all available)
  logical(kind=iwp) :: Timing = .false.           ! print the backend's timing table
end type Fock_Opt

! one extra request computed in the same pass over the vectors (definitions in Fock_Extra_Size)
type Fock_Extra
  integer(kind=iwp) :: Kind = 0                   ! Ext_IntPWXY, Ext_IntTUVX, Ext_Q, Ext_Vec
  type(DSBA_Type), pointer :: P => null()         ! MO set p: SB(iS)%A2(nP(iS),nBas(iS))
  type(DSBA_Type), pointer :: A => null()         ! active-type set: SB(iS)%A2(nA(iS),nBas(iS))
  type(DSBA_Type), pointer :: A2 => null()        ! optional second active set (null: A2 = A)
  integer(kind=iwp) :: nP(8) = 0, nA(8) = 0, nA2(8) = 0
  real(kind=wp), pointer :: G2(:) => null()       ! Ext_Q: 2-RDM over A
  real(kind=wp), pointer :: Res(:) => null()      ! result; size(Res) == Fock_Extra_Size(Ext)
  integer(kind=iwp) :: Lu(8) = -1                 ! Ext_Vec: units per vector symmetry
end type Fock_Extra

public :: Ext_IntPWXY, Ext_IntTUVX, Ext_Q, Ext_Vec, Fock_Auto, Fock_Build, Fock_ChoFull, Fock_ChoLK, Fock_ChoRed, Fock_Conv, &
          Fock_Dens, Fock_Dens_Set, Fock_Direct, Fock_ErrInput, Fock_ErrIO, Fock_ErrMem, Fock_Extra, Fock_Extra_Size, &
          Fock_nThreads, Fock_OK, Fock_Opt

contains

!***********************************************************************
subroutine Fock_Dens_Set(D,Sym,nBas,DAO,rc,X,nX,Y,XVec_Lu)
! Fills D after checking the dimensions against nBas(1:nSym) (nSym = DAO%nSym):
!   Sym in 1..nSym; DAO 'TRI' iff Y is absent and Sym = 1 (else 'REC' with blocks
!   nBas(iS) x nBas(Mul(iS,Sym))); X%SB(iS) nX(iS) x nBas(iS); Y%SB(iS) nX(iS) x nBas(Mul(iS,Sym)).
! X and nX are optional (needed only for the LK exchange) but must be given together; Y needs X.
! D (output) points to DAO, X, Y (inputs, target), see the module header for the lifetime.

  type(Fock_Dens), intent(out) :: D
  integer(kind=iwp), intent(in) :: Sym, nBas(8)
  type(DSBA_Type), target, intent(in) :: DAO
  integer(kind=iwp), intent(out) :: rc
  type(DSBA_Type), target, intent(in), optional :: X, Y
  integer(kind=iwp), intent(in), optional :: nX(8), XVec_Lu(8)
  integer(kind=iwp) :: iS, jS, nSym

  rc = Fock_ErrInput
  nSym = DAO%nSym
  if (present(X) .neqv. present(nX)) then
    write(u6,*) 'Fock_Dens_Set: X and nX must be given together'
    return
  end if
  if (present(Y) .and. (.not. present(X))) then
    write(u6,*) 'Fock_Dens_Set: Y given without X'
    return
  end if
  if ((Sym < 1) .or. (Sym > nSym)) then
    write(u6,*) 'Fock_Dens_Set: Sym out of range: ',Sym,nSym
    return
  end if
  if (present(X)) then
    if (X%nSym /= nSym) then
      write(u6,*) 'Fock_Dens_Set: X has nSym = ',X%nSym,', DAO has ',nSym
      return
    end if
  end if
  if ((.not. present(Y)) .and. (Sym == 1)) then
    if (DAO%iCase /= DSBA_TRI) then
      write(u6,*) 'Fock_Dens_Set: symmetric density with Sym = 1 needs DAO in TRI storage'
      return
    end if
  else if (DAO%iCase /= DSBA_REC) then
    write(u6,*) 'Fock_Dens_Set: non-symmetric density or Sym /= 1 needs DAO in REC storage'
    return
  end if
  do iS=1,nSym
    jS = Mul(iS,Sym)
    if (DAO%iCase == DSBA_REC) then
      if (.not. Has_Shape(DAO,iS,nBas(iS),nBas(jS))) then
        write(u6,*) 'Fock_Dens_Set: DAO block ',iS,' is not ',nBas(iS),' x ',nBas(jS)
        return
      end if
    end if
    if (present(X)) then
      if (.not. Has_Shape(X,iS,nX(iS),nBas(iS))) then
        write(u6,*) 'Fock_Dens_Set: X block ',iS,' is not ',nX(iS),' x ',nBas(iS)
        return
      end if
    end if
    if (present(Y)) then
      if (.not. Has_Shape(Y,iS,nX(iS),nBas(jS))) then
        write(u6,*) 'Fock_Dens_Set: Y block ',iS,' is not ',nX(iS),' x ',nBas(jS)
        return
      end if
    end if
  end do

  D%Sym = Sym
  D%DAO => DAO
  if (present(X)) then
    D%X => X
    D%nX(:) = nX(:)
  end if
  if (present(Y)) D%Y => Y
  if (present(XVec_Lu)) D%XVec_Lu(:) = XVec_Lu(:)
  rc = Fock_OK

end subroutine Fock_Dens_Set

!***********************************************************************
function Has_Shape(A,iS,n,m)
! .true. if block iS of A is n x m (an empty block n*m = 0 may be unassociated)

  logical(kind=iwp) :: Has_Shape
  type(DSBA_Type), intent(in) :: A
  integer(kind=iwp), intent(in) :: iS, n, m

  if (associated(A%SB(iS)%A2)) then
    Has_Shape = (size(A%SB(iS)%A2,1) == n) .and. (size(A%SB(iS)%A2,2) == m)
  else
    Has_Shape = (n*m == 0)
  end if

end function Has_Shape

!***********************************************************************
function Fock_Extra_Size(Ext)
! Number of elements of Ext%Res for the request Ext (the caller allocates Res with it):
!   Ext_IntPWXY: (pw|xy), p in P, w, x, y in A, compound-symmetry blocked as in CASSCF;
!                defined with the CASSCF port in P1 (returns -1 until then).
!   Ext_IntTUVX: (tu|v x~), t, u, v in A, x in A2 (A2 = A if absent), stored as the triangle
!                of triangles [[tu][vx]] over all nAct = sum(nA) orbitals:
!                nTri(nTri(nAct)) with nTri(n) = n(n+1)/2.
!   Ext_Q:       Q(p,a) = sum_{b in A2; c,d in A} (pb|cd) G2(a,b,c,d), p in P, a in A,
!                stored per irrep iS as Q(p,a), p = 1..nP(iS), a = 1..nA(iS): sum nP(iS)*nA(iS).
!   Ext_Vec:     no result in Res (vectors go to Ext%Lu): 0.
! Unknown kind: -1.

  integer(kind=iwp) :: Fock_Extra_Size
  type(Fock_Extra), intent(in) :: Ext
  integer(kind=iwp) :: nAct, nT

  select case (Ext%Kind)
    case (Ext_IntTUVX)
      nAct = sum(Ext%nA(:))
      nT = (nAct*(nAct+1))/2
      Fock_Extra_Size = (nT*(nT+1))/2
    case (Ext_Q)
      Fock_Extra_Size = sum(Ext%nP(:)*Ext%nA(:))
    case (Ext_Vec)
      Fock_Extra_Size = 0
    case default
      Fock_Extra_Size = -1
  end select

end function Fock_Extra_Size

!***********************************************************************
function Fock_nThreads()
! Number of OpenMP threads of the module (pymolcas sets OMP_NUM_THREADS = MOLCAS_THREADS);
! 1 without OpenMP. The one place to change if OpenMolcas gets its own thread-count routine.

# ifdef _OPENMP
  use omp_lib, only: omp_get_max_threads
# endif

  integer(kind=iwp) :: Fock_nThreads

# ifdef _OPENMP
  Fock_nThreads = omp_get_max_threads()
# else
  Fock_nThreads = 1
# endif

end function Fock_nThreads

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
    if (.not. associated(Dens(i)%DAO)) then
      write(u6,*) 'Fock_Build: density ',i,' not set (use Fock_Dens_Set)'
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

  ! required members per backend: the LK exchange needs the factor orbitals
  if (Backend == Fock_ChoLK) then
    do i=1,nDen
      if (all(cK(:,i) == Zero)) cycle
      if (.not. associated(Dens(i)%X)) then
        write(u6,*) 'Fock_Build: density ',i,' needs factor orbitals X for the LK exchange'
        return
      end if
    end do
  end if

  select case (Backend)
    case default
      ! the backends are added phase by phase (LK in P1, full/reduced Cholesky in P3,
      ! conventional in P4); none is implemented yet
      write(u6,*) 'Fock_Build: backend ',Backend,' not implemented yet'
      rc = Fock_ErrInput
  end select

end subroutine Fock_Build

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
