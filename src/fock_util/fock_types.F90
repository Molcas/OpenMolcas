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
! Module Fock_Types: the types, parameters and helpers of the Fock_Build interface. The
! interface and the meaning of every member are documented in module Fock_Builder
! (fock_builder.F90), which re-exports everything public here; callers use Fock_Builder.
!***********************************************************************

module Fock_Types

use Data_Structures, only: DSBA_Type
use Cho_PWXY, only: PWXY_Size
use Cho_JK2, only: JK2_Pairs_All, JK2_Pairs_Diag, JK2_Pairs_Lower, JK2_Size, JK2_Work
use Cho_FockAct, only: FockAct_G2Off
use Symmetry_Info, only: Mul
use Index_Functions, only: nTri_Elem
use Constants, only: Zero, One, Half
use Definitions, only: wp, iwp, u6

implicit none
private

! return codes
integer(kind=iwp), parameter :: Fock_OK = 0, Fock_ErrInput = 1, Fock_ErrMem = 2, Fock_ErrIO = 3
! backends
integer(kind=iwp), parameter :: Fock_Auto = 0, Fock_Conv = 1, Fock_ChoFull = 2, Fock_ChoRed = 3, Fock_ChoLK = 4, &
                                Fock_Direct = 5
! kinds of extras
integer(kind=iwp), parameter :: Ext_IntPWXY = 1, Ext_IntTUVX = 2, Ext_Q = 3, Ext_Vec = 4, Ext_IntJK2 = 5, Ext_FockAct = 6
! layouts of the Ext_IntTUVX result: the triangle of triangles, or the raw symmetry blocks
integer(kind=iwp), parameter :: TUVX_Packed = 0, TUVX_Blocks = 1
! modes of the cache of half-transformed vectors (Fock_Dens%XVec_Mode, Fock_Extra%Vec_Mode for Ext_Vec):
! none (vectors cut as usual), uncut (no cache, but the set-1 vectors computed as a cache would hold
! them), store (uncut, and written), read (taken from the cache where it is valid)
integer(kind=iwp), parameter :: XVec_None = 0, XVec_Uncut = 1, XVec_Store = 2, XVec_Read = 3
! storage cases of DSBA_Type (iCase set by Allocate_DSBA)
integer(kind=iwp), parameter :: DSBA_REC = 1, DSBA_TRI = 2
! the fraction of the free memory that the result and the accumulators of the Ext_IntJK2 extras
! may take (Fock_Extra_Size + Fock_Extra_Work); the backend checks it, a caller sizes its batches
! with it (the rest is for the vectors)
real(kind=wp), parameter :: Fock_JK2_MemFrac = Half

! one density; see the module header for the meaning and layout of each member
type Fock_Dens
  integer(kind=iwp) :: Sym = 1                    ! irrep of the density
  type(DSBA_Type), pointer :: DAO => null()       ! AO density (needed for J)
  type(DSBA_Type), pointer :: X => null()         ! LK factor orbitals X(a,k), first index (needed for LK K)
  type(DSBA_Type), pointer :: Y => null()         ! LK factor orbitals, second index (null: Y = X)
  integer(kind=iwp) :: nX(8) = 0                  ! number of factor orbitals per irrep
  real(kind=wp) :: YNorm = -One                   ! with Y: size of the generator of Y (LK screening only)
  integer(kind=iwp) :: XVec_Mode = XVec_None      ! cache of the X-half-transformed vectors: XVec_*
  integer(kind=iwp) :: XVec_Lu(8) = -1            ! units of that cache per vector symmetry (store/read)
end type Fock_Dens

! options
type Fock_Opt
  integer(kind=iwp) :: Backend = Fock_Auto        ! Fock_Auto, Fock_Conv, Fock_ChoFull, Fock_ChoRed, Fock_ChoLK
  ! nScreen, dmpk < 0: Fock_Build takes the running program's Cholesky input (SCRN, DMPK; module
  ! Fock_util_global), else that module's initializers; in RASSCF with CHO_CAS_DRV's 1e-2 reduction
  integer(kind=iwp) :: nScreen = -1               ! LK screening interval in reduced sets (0: first set only)
  real(kind=wp) :: dmpk = -One                    ! LK damping of the screening thresholds
  real(kind=wp) :: dFmat = -One                   ! LK threshold damping (< 0 or > 1: none, Cho_LK_ScreeningThreshold)
  integer(kind=iwp) :: nThr = 0                   ! threads (0: Fock_nThreads())
  integer(kind=iwp) :: MaxMem = 0                 ! memory in words (0: all available)
  logical(kind=iwp) :: Timing = .false.           ! print the backend's timing table
  logical(kind=iwp) :: LKExactBound = .true.      ! LK shell bound: exact (SCF) or non-exact (CASSCF)
  logical(kind=iwp) :: LKOrbCut = .false.         ! LK vector cut per orbital (LK_ThrV) instead of one threshold
end type Fock_Opt

! one extra request computed in the same pass over the vectors (definitions in Fock_Extra_Size)
type Fock_Extra
  integer(kind=iwp) :: Kind = 0                   ! Ext_IntPWXY, Ext_IntTUVX, Ext_Q, Ext_Vec, Ext_IntJK2, Ext_FockAct
  type(DSBA_Type), pointer :: P => null()         ! MO set p: SB(iS)%A2(nBas(iS),>=nP(iS))
  type(DSBA_Type), pointer :: A => null()         ! active-type set: SB(iS)%A2(nA(iS),nBas(iS))
  type(DSBA_Type), pointer :: A2 => null()        ! optional second active set (null: A2 = A)
  type(DSBA_Type), pointer :: D => null()         ! Ext_FockAct: active density, SB(iS)%A2(nA(iS),nA(iS))
  integer(kind=iwp) :: nP(8) = 0, nA(8) = 0, nA2(8) = 0
  integer(kind=iwp) :: iP0(8) = 0                 ! Ext_IntJK2: columns iP0+1..iP0+nP of P are the set p
  integer(kind=iwp) :: Pairs = JK2_Pairs_Lower    ! Ext_IntJK2: which pairs (t,u), JK2_Pairs_*
  integer(kind=iwp) :: iU0(8) = 0                 ! Ext_IntJK2: only the pairs with u = iU0+1..nA (0: all)
  real(kind=wp), pointer :: G2(:) => null()       ! Ext_Q: 2-RDM over A
  real(kind=wp), pointer :: Res(:) => null()      ! result; size(Res) == Fock_Extra_Size(Ext)
  integer(kind=iwp) :: Layout = TUVX_Packed       ! Ext_IntTUVX: TUVX_Packed or TUVX_Blocks
  integer(kind=iwp) :: Vec_Mode = XVec_None       ! Ext_Vec: XVec_Store or XVec_Read
  integer(kind=iwp) :: Lu(8) = -1                 ! Ext_Vec: units per vector symmetry
end type Fock_Extra

public :: DSBA_REC, DSBA_TRI, Ext_FockAct, Ext_IntJK2, Ext_IntPWXY, Ext_IntTUVX, Ext_Q, Ext_Vec, Fock_Auto, Fock_ChoFull, &
          Fock_ChoLK, Fock_ChoRed, Fock_Conv, Fock_Dens, Fock_Dens_Set, Fock_Direct, Fock_ErrInput, Fock_ErrIO, Fock_ErrMem, &
          Fock_Extra, Fock_Extra_Size, Fock_Extra_Work, Fock_JK2_MemFrac, Fock_nThreads, Fock_OK, Fock_Opt, JK2_Pairs_All, &
          JK2_Pairs_Diag, JK2_Pairs_Lower, TUVX_Blocks, TUVX_Packed, XVec_None, XVec_Read, XVec_Store, XVec_Uncut

contains

!***********************************************************************
subroutine Fock_Dens_Set(D,Sym,nBas,rc,DAO,X,nX,Y,XVec_Mode,XVec_Lu,YNorm)
! Fills D after checking the dimensions against nBas(1:nSym) (nSym from DAO or X):
!   Sym in 1..nSym; DAO 'TRI' iff Y is absent and Sym = 1 (else 'REC' with blocks
!   nBas(iS) x nBas(Mul(iS,Sym))); X%SB(iS) nBas(iS) x (>= nX(iS)); Y%SB(iS)
!   nBas(Mul(iS,Sym)) x (>= nX(iS)) (only the first nX(iS) columns are used).
! DAO (needed for J) and X with nX (needed for the LK exchange) are optional, but at least one
! must be given; X and nX come together, and Y needs X. With Y, YNorm >= 0 is required (the size
! of the generator of Y, used only by the LK screening). XVec_Mode (default XVec_None) and XVec_Lu:
! the cache of the X-half-transformed vectors; store and read need X and XVec_Lu.
! D (output) points to DAO, X, Y (inputs, target), see the module header for the lifetime.

  type(Fock_Dens), intent(out) :: D
  integer(kind=iwp), intent(in) :: Sym, nBas(:)
  integer(kind=iwp), intent(out) :: rc
  type(DSBA_Type), target, intent(in), optional :: DAO, X, Y
  integer(kind=iwp), intent(in), optional :: nX(8), XVec_Mode, XVec_Lu(8)
  real(kind=wp), intent(in), optional :: YNorm
  integer(kind=iwp) :: iS, jS, nSym, XMode

  rc = Fock_ErrInput
  if (present(X) .neqv. present(nX)) then
    write(u6,*) 'Fock_Dens_Set: X and nX must be given together'
    return
  end if
  if (present(Y) .and. (.not. present(X))) then
    write(u6,*) 'Fock_Dens_Set: Y given without X'
    return
  end if
  if (present(Y)) then
    if (.not. present(YNorm)) then
      write(u6,*) 'Fock_Dens_Set: Y given without YNorm'
      return
    end if
    if (.not. (YNorm >= Zero)) then
      write(u6,*) 'Fock_Dens_Set: YNorm must be >= 0, got ',YNorm
      return
    end if
  end if
  XMode = XVec_None
  if (present(XVec_Mode)) XMode = XVec_Mode
  if ((XMode < XVec_None) .or. (XMode > XVec_Read)) then
    write(u6,*) 'Fock_Dens_Set: unknown XVec_Mode ',XMode
    return
  end if
  if ((XMode /= XVec_None) .and. (.not. present(X))) then
    write(u6,*) 'Fock_Dens_Set: XVec_Mode needs X'
    return
  end if
  if (((XMode == XVec_Store) .or. (XMode == XVec_Read)) .and. (.not. present(XVec_Lu))) then
    write(u6,*) 'Fock_Dens_Set: XVec_Mode store/read needs XVec_Lu'
    return
  end if
  if (present(DAO)) then
    nSym = DAO%nSym
  else if (present(X)) then
    nSym = X%nSym
  else
    write(u6,*) 'Fock_Dens_Set: neither DAO nor X given'
    return
  end if
  if ((Sym < 1) .or. (Sym > nSym) .or. (size(nBas,kind=iwp) < nSym)) then
    write(u6,*) 'Fock_Dens_Set: Sym or nBas out of range: ',Sym,nSym,size(nBas,kind=iwp)
    return
  end if
  if (present(X)) then
    if (X%nSym /= nSym) then
      write(u6,*) 'Fock_Dens_Set: X has nSym = ',X%nSym,', expected ',nSym
      return
    end if
  end if
  if (present(DAO)) then
    if ((.not. present(Y)) .and. (Sym == 1)) then
      if (DAO%iCase /= DSBA_TRI) then
        write(u6,*) 'Fock_Dens_Set: symmetric density with Sym = 1 needs DAO in TRI storage'
        return
      end if
    else if (DAO%iCase /= DSBA_REC) then
      write(u6,*) 'Fock_Dens_Set: non-symmetric density or Sym /= 1 needs DAO in REC storage'
      return
    end if
  end if
  do iS=1,nSym
    jS = Mul(iS,Sym)
    if (present(DAO)) then
      if (DAO%iCase == DSBA_REC) then
        if (.not. Has_Shape(DAO,iS,nBas(iS),nBas(jS),.true.)) then
          write(u6,*) 'Fock_Dens_Set: DAO block ',iS,' is not ',nBas(iS),' x ',nBas(jS)
          return
        end if
      end if
    end if
    if (present(X)) then
      if (.not. Has_Shape(X,iS,nBas(iS),nX(iS),.false.)) then
        write(u6,*) 'Fock_Dens_Set: X block ',iS,' is not ',nBas(iS),' x (>=',nX(iS),')'
        return
      end if
    end if
    if (present(Y)) then
      if (.not. Has_Shape(Y,iS,nBas(jS),nX(iS),.false.)) then
        write(u6,*) 'Fock_Dens_Set: Y block ',iS,' is not ',nBas(jS),' x (>=',nX(iS),')'
        return
      end if
    end if
  end do

  D%Sym = Sym
  if (present(DAO)) D%DAO => DAO
  if (present(X)) then
    D%X => X
    D%nX(:) = nX(:)
  end if
  if (present(Y)) then
    D%Y => Y
    D%YNorm = YNorm
  end if
  D%XVec_Mode = XMode
  if (present(XVec_Lu)) D%XVec_Lu(:) = XVec_Lu(:)
  rc = Fock_OK

end subroutine Fock_Dens_Set

!***********************************************************************
function Has_Shape(A,iS,n,m,Exact)
! .true. if block iS of A has n rows and m columns (Exact) or at least m columns (not Exact);
! an empty block (n*m = 0) may be unassociated.

  logical(kind=iwp) :: Has_Shape
  type(DSBA_Type), intent(in) :: A
  integer(kind=iwp), intent(in) :: iS, n, m
  logical(kind=iwp), intent(in) :: Exact

  if (associated(A%SB(iS)%A2)) then
    if (Exact) then
      Has_Shape = (size(A%SB(iS)%A2,1,kind=iwp) == n) .and. (size(A%SB(iS)%A2,2,kind=iwp) == m)
    else
      Has_Shape = (size(A%SB(iS)%A2,1,kind=iwp) == n) .and. (size(A%SB(iS)%A2,2,kind=iwp) >= m)
    end if
  else
    Has_Shape = (n*m == 0)
  end if

end function Has_Shape

!***********************************************************************
function Fock_Extra_Size(Ext)
! Number of elements of Ext%Res for the request Ext (the caller allocates Res with it):
!   Ext_IntPWXY: (pw|xy), p in P, w, x, y in A, blocked over sym(p), sym(w), sym(x) <= sym(y)
!                as required by RASSCF (layout: module Cho_PWXY): PWXY_Size(nSym,nP,nA).
!   Ext_IntTUVX: (tu|v x~), t, u, v in A, x in A2 (A2 = A if absent), stored as the triangle
!                of triangles [[tu][vx]] over all nAct = sum(nA) orbitals:
!                nTri(nTri(nAct)) with nTri(n) = n(n+1)/2 (Layout = TUVX_Packed); or
!                (Layout = TUVX_Blocks) the unpacked symmetry blocks (tu|v x~) as FockAct_Batch
!                (module Cho_FockAct) accumulates them (blocks outside its symmetry-unique set stay
!                zero), in the layout of G2_Type case 1 (Data_Structures): size nG2 of FockAct_G2Off.
!   Ext_Q:       Q(p,a) = sum_{b in A2; c,d in A} (pb|cd) G2(a,b,c,d), p in P, a in A,
!                stored per irrep iS as Q(p,a), p = 1..nP(iS), a = 1..nA(iS): sum nP(iS)*nA(iS).
!   Ext_Vec:     no result in Res (vectors go to Ext%Lu): 0.
!   Ext_FockAct: F(a,b), a, b AO, the active Fock matrix in REC storage per irrep (Sym = 1):
!                sum nBas(iS)**2, nBas(iS) the second extent of A%SB(iS)%A2.
!   Ext_IntJK2:  J^tu(p,q) = (pq|tu) and K^tu(p,q) = (pt|qu), t, u in A, p, q in P (columns
!                iP0+1..iP0+nP), per pair (t,u) of Ext%Pairs with u = iU0+1..nA; layout and
!                size: module Cho_JK2 (JK2_Size; -1 for an unknown Pairs value or range).
! Unknown kind: -1.

  integer(kind=iwp) :: Fock_Extra_Size
  type(Fock_Extra), intent(in) :: Ext
  integer(kind=iwp) :: iASQ(8,8,8), iS, nAct, nT

  select case (Ext%Kind)
    case (Ext_IntPWXY)
      if (associated(Ext%A)) then
        Fock_Extra_Size = PWXY_Size(Ext%A%nSym,Ext%nP,Ext%nA)
      else
        Fock_Extra_Size = -1
      end if
    case (Ext_IntTUVX)
      if (Ext%Layout == TUVX_Blocks) then
        if (associated(Ext%A)) then
          call FockAct_G2Off(Ext%A%nSym,Ext%nA,iASQ,Fock_Extra_Size)
        else
          Fock_Extra_Size = -1
        end if
      else
        nAct = sum(Ext%nA(:))
        nT = nTri_Elem(nAct)
        Fock_Extra_Size = nTri_Elem(nT)
      end if
    case (Ext_Q)
      Fock_Extra_Size = sum(Ext%nP(:)*Ext%nA(:))
    case (Ext_Vec)
      Fock_Extra_Size = 0
    case (Ext_FockAct)
      if (associated(Ext%A)) then
        Fock_Extra_Size = 0
        do iS=1,Ext%A%nSym
          Fock_Extra_Size = Fock_Extra_Size+size(Ext%A%SB(iS)%A2,2,kind=iwp)**2
        end do
      else
        Fock_Extra_Size = -1
      end if
    case (Ext_IntJK2)
      if (associated(Ext%A)) then
        Fock_Extra_Size = JK2_Size(Ext%A%nSym,Ext%Pairs,Ext%nA,Ext%iU0,Ext%nP)
      else
        Fock_Extra_Size = -1
      end if
    case default
      Fock_Extra_Size = -1
  end select

end function Fock_Extra_Size

!***********************************************************************
function Fock_Extra_Work(Ext,nBas)
! Words of backend work space that the request Ext holds over the whole vector pass, in addition
! to Res (per-batch and per-reduced-set scratch not included):
!   Ext_IntJK2: the AO accumulators (JK2_Work, module Cho_JK2); all other kinds: 0.
!   nBas(1:nSym) (in)

  integer(kind=iwp) :: Fock_Extra_Work
  type(Fock_Extra), intent(in) :: Ext
  integer(kind=iwp), intent(in) :: nBas(8)

  Fock_Extra_Work = 0
  if (Ext%Kind == Ext_IntJK2) then
    if (associated(Ext%A)) Fock_Extra_Work = JK2_Work(Ext%A%nSym,Ext%Pairs,Ext%nA,Ext%iU0,nBas)
  end if

end function Fock_Extra_Work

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

end module Fock_Types
