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
! Copyright (C) Mickael G. Delcey                                      *
!               2026, Roland Lindh                                     *
!***********************************************************************

!***********************************************************************
! Module Cho_JK2: the Coulomb- and exchange-type integrals of orbital pairs (the extra Ext_IntJK2
! of Fock_Build), from Cholesky vectors, exact (no screening):
!
!   J^tu(p,q) = (pq|tu) = sum_J L(pq,J) L(tu,J),   K^tu(p,q) = (pt|qu) = sum_J L(pt,J) L(qu,J)
!
! t, u in an orbital set A, p, q in an MO set C (columns iP0+1..iP0+nP of P).
! J^ut = J^tu and K^ut(p,q) = K^tu(q,p), so only pairs t <= u (in the pair order below) are
! stored, also for sym(t) /= sym(u).
!
! Pairs (selector Pairs), with a range of u per irrep: u = iU0+1..nA (iU0 = 0: all u; the
! orbitals 1..nA of A are used, t runs from 1):
!   JK2_Pairs_Lower  t <= u, sym(t) = sym(u)   (all pairs of one irrep with u in the range)
!   JK2_Pairs_Diag   t = u
!   JK2_Pairs_All    t <= u for all irreps, also sym(t) /= sym(u) (SO-SCI); the kernels are here,
!                    JK2_Size accepts it only when JK2_All_Enabled (set when the Fock_Build_LK
!                    backend accumulates J for all vector symmetries: until then -1, Fock_ErrInput)
!
! Layout of the result (general, so that JK2_Pairs_All needs no change of it): the pairs in the
! order sym(u) = 1..nSym, sym(t) = 1..sym(u), then u = iU0+1..nA(sym u), t = 1..(u if sym(t) =
! sym(u), else nA(sym t)); Lower and Diag store the subset sym(t) = sym(u) (Diag: t = u) in this
! order. A range of u is a contiguous slice of the records of all u, so a caller can split the
! pairs over several calls (consecutive u ranges) and gets the same records.
! One record per pair, with Stu = Mul(sym t, sym u):
!   [ J^tu(p,q): blocks sym(p) = 1..nSym, sym(q) = Mul(sym p,Stu), nP(sym p) x nP(sym q), p fastest ]
!   [ K^tu(p,q): blocks sym(p) = 1..nSym, sym(q) = Mul(Mul(sym p,sym t),sym u), same shape ]
! For sym(t) = sym(u): sym(q) = sym(p) in both parts. These are the records of the MCLR
! preconditioner integrals (LuChoInt(1): Diag over the inactive orbitals, C = the non-inactive
! columns; LuChoInt(2): Lower over the active orbitals, C = all columns).
!
! Symmetry: J^tu(p,q) and K^tu(p,q) are nonzero only for sym(q) = Mul(sym p,Stu) (both parts
! have the same blocks). Lower/Diag are tested in C1 (MCLR with Cholesky is C1 only); nSym > 1
! and JK2_Pairs_All are tested by RASSCF SO-SCI (test additional/878, D2h against C1).
!
! Memory: JK2_Size (result) and JK2_Work (accumulators); a caller and the backend size them
! against Fock_JK2_MemFrac of the free memory (module Fock_Types). Work (JK2_Work): per pair the
! AO matrices J^tu(a,b) (Stu = 1: TRI per irrep; Stu /= 1: one block per irrep pair sym(a) >
! sym(b), a fastest, as the reduced sets hold them) and K^tu(a,b) (the blocks sym(b) =
! Mul(sym a,Stu)), accumulated over all vectors and transformed to the MO basis at the end
! (JK2_Tra); per reduced set J^tu in reduced storage and the rows Ld of the batch.
! The former CHO_Prec_MCLR (M. G. Delcey), with all dimensions as arguments.
!***********************************************************************

module Cho_JK2

use Index_Functions, only: nTri_Elem
use Symmetry_Info, only: Mul
use Data_Structures, only: Allocate_DT, Deallocate_DT, DSBA_Type, SBA_Type
use BLAS_wrappers, only: dgemm_, dspmv_
use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Zero, One
use Definitions, only: wp, iwp

implicit none
private

integer(kind=iwp), parameter :: JK2_Pairs_Lower = 1, JK2_Pairs_Diag = 2, JK2_Pairs_All = 3
! JK2_Pairs_All is accepted by JK2_Size (and so by Fock_Build) only when this is .true.: set it
! together with the Fock_Build_LK backend that calls JK2_RS_Begin/JK2_AccJ/JK2_RS_End for every
! vector symmetry with pairs (JK2_nPairSym); with J accumulated for JSYM = 1 only, the J^tu of
! the pairs sym(t) /= sym(u) would be missing
logical(kind=iwp), parameter :: JK2_All_Enabled = .false.

! the accumulators of one Ext_IntJK2 request (see the module header); a pair class is (st,su),
! st = sym(t) <= su = sym(u), its pairs in the order u, then t (as in the result)
type JK2_Acc_Type
  integer(kind=iwp) :: nSym = 0, Pairs = 0
  integer(kind=iwp) :: nA(8) = 0, iU0(8) = 0, nBas(8) = 0
  integer(kind=iwp) :: nPr(8) = 0                 ! pairs with sym(t) = sym(u) = iS
  integer(kind=iwp) :: iPr0(8) = 0                ! offset of those pairs in the pair order
  integer(kind=iwp) :: nPrT = 0                   ! all pairs
  integer(kind=iwp) :: iTr0(8) = 0, nTrT = 0      ! offset of irrep iS in a TRI AO matrix, its size
  integer(kind=iwp) :: nPc(8,8) = 0               ! pairs of the class (st,su)
  integer(kind=iwp) :: iJl0(8,8) = 0              ! offset of the class among the pairs with its Stu (columns of Jrs)
  integer(kind=iwp) :: iJ0(8,8) = 0               ! offset of the class in JAO
  integer(kind=iwp) :: nJ(8) = 0                  ! words of J^tu(a,b) of one pair with Stu
  integer(kind=iwp) :: iSq0(8,8) = 0              ! Stu /= 1: offset of the block (sa, Mul(sa,Stu) < sa) in it, (sa,Stu)
  integer(kind=iwp) :: iK0(8,8,8) = 0             ! offset in KAO of the slab (sa,st,su): the blocks
                                                  ! (nBas(sa),nBas(Mul(sa,Stu))) of all pairs of the class
  integer(kind=iwp) :: JSym_RS = 0                ! vector symmetry of the current reduced set (Jrs)
  real(kind=wp), allocatable :: JAO(:)            ! J^tu(a,b) per pair: TRI (Stu = 1) or the blocks sa > sb
  real(kind=wp), allocatable :: KAO(:)            ! K^tu(a,b), slabs (sa,st,su)
  real(kind=wp), allocatable :: Jrs(:,:)          ! J^tu in reduced storage of the current reduced set, (nRS,pairs of JSym_RS)
  real(kind=wp), allocatable :: Ld(:,:)           ! L(tu,J) of the pairs of one class and batch, (max nPc,nVec)
end type JK2_Acc_Type

! mma_allocate/mma_deallocate for arrays of JK2_Acc_Type (template at the end)
interface mma_allocate
  module procedure :: jk2acc_mma_allo_1D, jk2acc_mma_allo_1D_lim
end interface
interface mma_deallocate
  module procedure :: jk2acc_mma_free_1D
end interface

public :: JK2_Acc_Type, JK2_AccJ, JK2_AccK, JK2_Free, JK2_Init, JK2_nPairSym, JK2_Pairs_All, JK2_Pairs_Diag, JK2_Pairs_Lower, &
          JK2_RS_Begin, JK2_RS_End, JK2_Size, JK2_Tra, JK2_Work, mma_allocate, mma_deallocate

contains

!***********************************************************************
function JK2_nClass(Pairs,nA,iU0,st,su) result(n)
! Number of pairs of the class (st,su), st <= su, with u = iU0(su)+1..nA(su).

  integer(kind=iwp) :: n
  integer(kind=iwp), intent(in) :: Pairs, nA(8), iU0(8), st, su

  if (st == su) then
    if (Pairs == JK2_Pairs_Diag) then
      n = nA(su)-iU0(su)
    else
      n = nTri_Elem(nA(su))-nTri_Elem(iU0(su))
    end if
  else if (Pairs == JK2_Pairs_All) then
    n = nA(st)*(nA(su)-iU0(su))
  else
    n = 0
  end if

end function JK2_nClass

!***********************************************************************
function JK2_Valid(nSym,Pairs,nA,iU0) result(Valid)
! A known Pairs value and ranges 0 <= iU0 <= nA.

  logical(kind=iwp) :: Valid
  integer(kind=iwp), intent(in) :: nSym, Pairs, nA(8), iU0(8)

  Valid = ((Pairs == JK2_Pairs_Lower) .or. (Pairs == JK2_Pairs_Diag) .or. (Pairs == JK2_Pairs_All)) .and. &
          all(iU0(1:nSym) >= 0) .and. all(iU0(1:nSym) <= nA(1:nSym))

end function JK2_Valid

!***********************************************************************
function JK2_nRec(nSym,Stu,nP) result(n)
! Words of the result record of one pair with Stu: J and K, blocks (sym p, Mul(sym p,Stu)).

  integer(kind=iwp) :: n
  integer(kind=iwp), intent(in) :: nSym, Stu, nP(8)
  integer(kind=iwp) :: iS

  n = 0
  do iS=1,nSym
    n = n+2*nP(iS)*nP(Mul(iS,Stu))
  end do

end function JK2_nRec

!***********************************************************************
function JK2_nJ(nSym,Stu,nBas) result(n)
! Words of the AO accumulator J^tu(a,b) of one pair: TRI per irrep (Stu = 1), else the blocks
! sym(a) > sym(b) = Mul(sym a,Stu).

  integer(kind=iwp) :: n
  integer(kind=iwp), intent(in) :: nSym, Stu, nBas(8)
  integer(kind=iwp) :: iS

  n = 0
  do iS=1,nSym
    if (Stu == 1) then
      n = n+nTri_Elem(nBas(iS))
    else if (Mul(iS,Stu) < iS) then
      n = n+nBas(iS)*nBas(Mul(iS,Stu))
    end if
  end do

end function JK2_nJ

!***********************************************************************
function JK2_nK(nSym,Stu,nBas) result(n)
! Words of the AO accumulator K^tu(a,b) of one pair: the blocks (sym a, Mul(sym a,Stu)).

  integer(kind=iwp) :: n
  integer(kind=iwp), intent(in) :: nSym, Stu, nBas(8)
  integer(kind=iwp) :: iS

  n = 0
  do iS=1,nSym
    n = n+nBas(iS)*nBas(Mul(iS,Stu))
  end do

end function JK2_nK

!***********************************************************************
function JK2_Size(nSym,Pairs,nA,iU0,nP)
! Size of the result for nA(iS) orbitals t, u (u > iU0(iS)) and nP(iS) orbitals p, q per irrep;
! -1 for a Pairs value that is not implemented (JK2_Pairs_All without JK2_All_Enabled) or a
! range outside 0 <= iU0 <= nA.

  integer(kind=iwp) :: JK2_Size
  integer(kind=iwp), intent(in) :: nSym, Pairs, nA(8), iU0(8), nP(8)
  integer(kind=iwp) :: st, su

  if ((.not. JK2_Valid(nSym,Pairs,nA,iU0)) .or. ((Pairs == JK2_Pairs_All) .and. (.not. JK2_All_Enabled))) then
    JK2_Size = -1
    return
  end if
  JK2_Size = 0
  do su=1,nSym
    do st=1,su
      JK2_Size = JK2_Size+JK2_nClass(Pairs,nA,iU0,st,su)*JK2_nRec(nSym,Mul(st,su),nP)
    end do
  end do

end function JK2_Size

!***********************************************************************
function JK2_Work(nSym,Pairs,nA,iU0,nBas)
! Words of the AO accumulators JAO and KAO (held over the whole vector pass); the reduced-set
! accumulator Jrs (nRS per pair of the vector symmetry, JK2_nPairSym) comes in addition, per
! reduced set (in the backend's batch sizing).

  integer(kind=iwp) :: JK2_Work
  integer(kind=iwp), intent(in) :: nSym, Pairs, nA(8), iU0(8), nBas(8)
  integer(kind=iwp) :: st, Stu, su

  JK2_Work = 0
  if (.not. JK2_Valid(nSym,Pairs,nA,iU0)) return
  do su=1,nSym
    do st=1,su
      Stu = Mul(st,su)
      JK2_Work = JK2_Work+JK2_nClass(Pairs,nA,iU0,st,su)*(JK2_nJ(nSym,Stu,nBas)+JK2_nK(nSym,Stu,nBas))
    end do
  end do

end function JK2_Work

!***********************************************************************
subroutine JK2_Init(Acc,nSym,Pairs,nA,iU0,nBas)
! Sets the dimensions and allocates the AO accumulators, zeroed (on every process: each one adds
! its own vectors, JK2_Tra's caller sums the results over the processes).
!   Acc (out); nSym, Pairs, nA(8), iU0(8), nBas(8) (in)

  type(JK2_Acc_Type), intent(out) :: Acc
  integer(kind=iwp), intent(in) :: nSym, Pairs, nA(8), iU0(8), nBas(8)
  integer(kind=iwp) :: iJ, iK, iS, iSq, iT, nLoc(8), sa, st, Stu, su

  Acc%nSym = nSym
  Acc%Pairs = Pairs
  Acc%nA(1:nSym) = nA(1:nSym)
  Acc%iU0(1:nSym) = iU0(1:nSym)
  Acc%nBas(1:nSym) = nBas(1:nSym)
  iT = 0
  do iS=1,nSym
    Acc%iTr0(iS) = iT
    iT = iT+nTri_Elem(nBas(iS))
  end do
  Acc%nTrT = iT
  do Stu=1,nSym
    Acc%nJ(Stu) = JK2_nJ(nSym,Stu,nBas)
    iSq = 0
    do sa=1,nSym
      Acc%iSq0(sa,Stu) = iSq
      if ((Stu /= 1) .and. (Mul(sa,Stu) < sa)) iSq = iSq+nBas(sa)*nBas(Mul(sa,Stu))
    end do
  end do
  Acc%nPrT = 0
  nLoc(:) = 0
  iJ = 0
  iK = 0
  do su=1,nSym
    do st=1,su
      Stu = Mul(st,su)
      Acc%nPc(st,su) = JK2_nClass(Pairs,nA,iU0,st,su)
      if (st == su) then
        Acc%nPr(su) = Acc%nPc(st,su)
        Acc%iPr0(su) = Acc%nPrT
      end if
      Acc%iJl0(st,su) = nLoc(Stu)
      Acc%iJ0(st,su) = iJ
      do sa=1,nSym
        Acc%iK0(sa,st,su) = iK
        iK = iK+nBas(sa)*nBas(Mul(sa,Stu))*Acc%nPc(st,su)
      end do
      nLoc(Stu) = nLoc(Stu)+Acc%nPc(st,su)
      iJ = iJ+Acc%nJ(Stu)*Acc%nPc(st,su)
      Acc%nPrT = Acc%nPrT+Acc%nPc(st,su)
    end do
  end do
  call mma_allocate(Acc%JAO,iJ,Label='JK2_JAO')
  call mma_allocate(Acc%KAO,iK,Label='JK2_KAO')
  Acc%JAO(:) = Zero
  Acc%KAO(:) = Zero

end subroutine JK2_Init

!***********************************************************************
function JK2_nPairSym(Acc,JSYM) result(n)
! Number of pairs with Mul(sym t,sym u) = JSYM: the columns of Jrs for the reduced sets of
! vector symmetry JSYM (0: no J accumulation needed for that symmetry).

  integer(kind=iwp) :: n
  type(JK2_Acc_Type), intent(in) :: Acc
  integer(kind=iwp), intent(in) :: JSYM
  integer(kind=iwp) :: st, su

  n = 0
  do su=1,Acc%nSym
    do st=1,su
      if (Mul(st,su) == JSYM) n = n+Acc%nPc(st,su)
    end do
  end do

end function JK2_nPairSym

!***********************************************************************
subroutine JK2_RS_Begin(Acc,nRS,nVec,JSYM)
! Allocates (zeroed) the reduced-storage accumulator of J for a reduced set of dimension nRS and
! vector symmetry JSYM (default 1), batches of at most nVec vectors, and the scratch Ld.

  type(JK2_Acc_Type), intent(inout) :: Acc
  integer(kind=iwp), intent(in) :: nRS, nVec
  integer(kind=iwp), intent(in), optional :: JSYM
  integer(kind=iwp) :: mPc, st, su

  Acc%JSym_RS = 1
  if (present(JSYM)) Acc%JSym_RS = JSYM
  call mma_allocate(Acc%Jrs,nRS,JK2_nPairSym(Acc,Acc%JSym_RS),Label='JK2_Jrs')
  Acc%Jrs(:,:) = Zero
  mPc = 0
  do su=1,Acc%nSym
    do st=1,su
      if (Mul(st,su) == Acc%JSym_RS) mPc = max(mPc,Acc%nPc(st,su))
    end do
  end do
  call mma_allocate(Acc%Ld,max(1,mPc),nVec,Label='JK2_Ld')

end subroutine JK2_RS_Begin

!***********************************************************************
subroutine JK2_AccJ(Acc,Lrs,Lxy,JNUM,JSYM)
! J^tu(rs) += sum_J L(rs,J) L(tu,J) for the JNUM vectors of symmetry JSYM (default 1; the one of
! JK2_RS_Begin) of one batch, for the pairs with Mul(sym t,sym u) = JSYM.
!   Lrs (in)  L(rs,J) of the current reduced set (nRS x >= JNUM)
!   Lxy (in)  L(tu,J), SBA iSwap = 5, from LK_Act_Vecs: JSYM = 1 the column-wise upper
!             triangle of irrep st ((t,u), t <= u, at nTri(u-1)+t = the pair order; the pairs
!             u > iU0 start at nTri(iU0)+1); JSYM /= 1 the block (st,su), st < su, stored in
!             Lxy%SB(st), t fastest (the pairs u > iU0 start at iU0*nA(st)+1); the stored rows
!             are copied to Ld (contiguous, ld = size(Ld,1))

  type(JK2_Acc_Type), intent(inout) :: Acc
  real(kind=wp), intent(in) :: Lrs(:,:)
  type(SBA_Type), intent(in) :: Lxy
  integer(kind=iwp), intent(in) :: JNUM
  integer(kind=iwp), intent(in), optional :: JSYM
  integer(kind=iwp) :: jS, jv, n, nPc, nRS, st, su, t
  character(len=40) :: Txt

  jS = 1
  if (present(JSYM)) jS = JSYM
  if (jS /= Acc%JSym_RS) then
    write(Txt,'(A,I2,A,I2)') 'JSYM = ',jS,', reduced set ',Acc%JSym_RS
    call SysAbendMsg('JK2_AccJ','vector symmetry differs from JK2_RS_Begin',Txt)
  end if
  nRS = size(Lrs,1)
  if ((nRS < 1) .or. (JNUM < 1)) return
  do su=1,Acc%nSym
    do st=1,su
      if (Mul(st,su) /= jS) cycle
      nPc = Acc%nPc(st,su)
      if (nPc == 0) cycle
      n = Acc%nA(su)
      do jv=1,JNUM
        if (st /= su) then
          Acc%Ld(1:nPc,jv) = Lxy%SB(st)%A2(Acc%iU0(su)*Acc%nA(st)+1:n*Acc%nA(st),jv)
        else if (Acc%Pairs == JK2_Pairs_Diag) then
          do t=Acc%iU0(su)+1,n
            Acc%Ld(t-Acc%iU0(su),jv) = Lxy%SB(su)%A2(nTri_Elem(t),jv)
          end do
        else
          Acc%Ld(1:nPc,jv) = Lxy%SB(su)%A2(nTri_Elem(Acc%iU0(su))+1:nTri_Elem(n),jv)
        end if
      end do
      call DGEMM_('N','T',nRS,nPc,JNUM,One,Lrs,nRS,Acc%Ld,size(Acc%Ld,1),One,Acc%Jrs(:,Acc%iJl0(st,su)+1:),nRS)
    end do
  end do

end subroutine JK2_AccJ

!***********************************************************************
subroutine JK2_RS_End(Acc,iLoc,JSYM)
! Adds J^tu of the current reduced set (at iLoc, vector symmetry JSYM, default 1) to the AO
! accumulator and frees Jrs and Ld.

  type(JK2_Acc_Type), target, intent(inout) :: Acc
  integer(kind=iwp), intent(in) :: iLoc
  integer(kind=iwp), intent(in), optional :: JSYM
  integer(kind=iwp) :: iOff, ip, irc, jl, jS, nRS, st, su
  character(len=40) :: Txt
  type(DSBA_Type) :: Tmp(1)

  jS = 1
  if (present(JSYM)) jS = JSYM
  nRS = size(Acc%Jrs,1)
  do su=1,Acc%nSym
    do st=1,su
      if (Mul(st,su) /= jS) cycle
      do ip=1,Acc%nPc(st,su)
        jl = Acc%iJl0(st,su)+ip
        iOff = Acc%iJ0(st,su)+(ip-1)*Acc%nJ(jS)
        if (jS == 1) then
          call Allocate_DT(Tmp(1),Acc%nBas,Acc%nBas,Acc%nSym,aCase='TRI',Ref=Acc%JAO(iOff+1:iOff+Acc%nTrT))
          call swap_rs2full(irc,iLoc,nRS,1,1,Tmp,Acc%Jrs(:,jl),.true.)
          call Deallocate_DT(Tmp(1))
          if (irc /= 0) then
            write(Txt,'(A,I6)') 'rc = ',irc
            call SysAbendMsg('JK2_RS_End','swap_rs2full failed',Txt)
          end if
        else
          call JK2_RS2Sq(Acc%nBas,Acc%iSq0(:,jS),Acc%nJ(jS),Acc%JAO(iOff+1:),nRS,Acc%Jrs(:,jl),jS,iLoc)
        end if
      end do
    end do
  end do
  call mma_deallocate(Acc%Jrs)
  if (allocated(Acc%Ld)) call mma_deallocate(Acc%Ld)
  Acc%JSym_RS = 0

end subroutine JK2_RS_End

!***********************************************************************
subroutine JK2_RS2Sq(nBas,iSq0,nJ,JSq,nRS,Xab,jSym,iLoc)
! Scatter-add of the reduced-set vector Xab (reduced set at iLoc, vector symmetry jSym /= 1) into
! the blocks (sa,sb), sa > sb, Mul(sa,sb) = jSym, of JSq (a fastest, block offsets iSq0(sa)). The
! reduced sets hold each AO pair once with Sym(a) > Sym(b); a pair with Sym(a) < Sym(b) would be
! stored transposed (J^tu(a,b) is symmetric in a, b). Same index chain as LK_RS2Full_Add.
!   nBas(8), iSq0(8), nJ (in); JSq(nJ) (inout); nRS, Xab(nRS), jSym, iLoc (in)

  use Cholesky, only: iBas, iiBstR, IndRed, iRS2F, nnBstR

  integer(kind=iwp), intent(in) :: nBas(8), iSq0(8), nJ, nRS, jSym, iLoc
  real(kind=wp), intent(inout) :: JSq(nJ)
  real(kind=wp), intent(in) :: Xab(nRS)
  integer(kind=iwp) :: iag, ias, ibg, ibs, iRab, jRab, k, kRab, sa, sb
  character(len=60) :: Txt
  integer(kind=iwp), external :: cho_isao

  if (nRS /= nnBstR(jSym,iLoc)) then
    write(Txt,'(A,I10,A,I10)') 'nRS = ',nRS,', nnBstR = ',nnBstR(jSym,iLoc)
    call SysAbendMsg('JK2_RS2Sq','reduced-set dimension',Txt)
  end if
  do jRab=1,nRS
    kRab = iiBstR(jSym,iLoc)+jRab
    iRab = IndRed(kRab,iLoc)
    iag = iRS2F(1,iRab) ! global addresses
    ibg = iRS2F(2,iRab)
    sa = cho_isao(iag)
    sb = cho_isao(ibg)
    ias = iag-iBas(sa)
    ibs = ibg-iBas(sb)
    if (sa < sb) then
      k = sa
      sa = sb
      sb = k
      k = ias
      ias = ibs
      ibs = k
    end if
    k = iSq0(sa)+ias+(ibs-1)*nBas(sa)
    JSq(k) = JSq(k)+Xab(jRab)
  end do

end subroutine JK2_RS2Sq

!***********************************************************************
subroutine JK2_AccK(Acc,Lat,JSYM,JNUM)
! K^tu(a,b) += sum_J L(a u,J) L(b t,J) for the pairs t <= u (u > iU0), the JNUM vectors of
! symmetry JSYM of one batch. For the class (st,su): a in sa = Mul(su,JSYM), b in sb =
! Mul(st,JSYM). For each u ONE DGEMM over the vectors gives the pairs (t,u) of all t of the class:
!   K(a,(b,t)) += Lat(a,u,J) Lat(b,t,J)^T,  M = nBas(sa), N = nBas(sb)*nT, inner JNUM,
!   lda = nBas(sa)*nA(su), ldb = nBas(sb)*nA(st)  (Lat(:,u,:) and the rows (b,t) of Lat(:,:,:))
! with nT = u (st = su; Diag: N = nBas(sb), t = u) or nA(st) (st < su), which are the
! consecutive (nBas(sa),nBas(sb)) blocks of the pairs (1,u)..(nT,u) in the slab (sa,st,su). The
! operands are passed as sections that run to the end of their arrays (DGEMM reads beyond the
! first column; never a section shorter than what DGEMM uses). Elements of the pointer
! components of Lat cannot be passed instead (no sequence association for pointer arrays).
!   Lat (in)  L(a,t,J), SBA iSwap = 1 (Lat%SB(s)%A3(a,t,J), a in s), from LK_Act_Vecs

  type(JK2_Acc_Type), intent(inout) :: Acc
  type(SBA_Type), intent(in) :: Lat
  integer(kind=iwp), intent(in) :: JSYM, JNUM
  integer(kind=iwp) :: iOff, lda, ldb, nba, nbb, nN, sa, sb, st, su, u

  if (JNUM < 1) return
  do su=1,Acc%nSym
    do st=1,su
      if (Acc%nPc(st,su) == 0) cycle
      sa = Mul(su,JSYM)
      sb = Mul(st,JSYM)
      nba = Acc%nBas(sa)
      nbb = Acc%nBas(sb)
      if (nba*nbb == 0) cycle
      lda = nba*Acc%nA(su)
      ldb = nbb*Acc%nA(st)
      do u=Acc%iU0(su)+1,Acc%nA(su)
        if (st /= su) then
          iOff = Acc%iK0(sa,st,su)+nba*nbb*(u-1-Acc%iU0(su))*Acc%nA(st)
          nN = nbb*Acc%nA(st)
          call DGEMM_('N','T',nba,nN,JNUM,One,Lat%SB(sa)%A1(nba*(u-1)+1:),lda,Lat%SB(sb)%A1,ldb,One,Acc%KAO(iOff+1:),nba)
        else if (Acc%Pairs == JK2_Pairs_Diag) then
          iOff = Acc%iK0(sa,st,su)+nba*nbb*(u-1-Acc%iU0(su))
          call DGEMM_('N','T',nba,nbb,JNUM,One,Lat%SB(sa)%A1(nba*(u-1)+1:),lda,Lat%SB(sb)%A1(nbb*(u-1)+1:),ldb,One, &
                      Acc%KAO(iOff+1:),nba)
        else
          iOff = Acc%iK0(sa,st,su)+nba*nbb*(nTri_Elem(u-1)-nTri_Elem(Acc%iU0(su)))
          nN = nbb*u
          call DGEMM_('N','T',nba,nN,JNUM,One,Lat%SB(sa)%A1(nba*(u-1)+1:),lda,Lat%SB(sb)%A1,ldb,One,Acc%KAO(iOff+1:),nba)
        end if
      end do
    end do
  end do

end subroutine JK2_AccK

!***********************************************************************
subroutine JK2_Tra(Acc,P,iP0,nP,Res)
! MO transformation of the AO accumulators into Res (layout of the module header), per pair with
! Stu = Mul(sym t,sym u) and the blocks (sym p, sym q = Mul(sym p,Stu)):
!   J(p,q) = sum_ab C(a,p) J(a,b) C(b,q),  K(p,q) = sum_ab C(a,q) K(a,b) C(b,p)  [= (pt|qu)]
! with C = columns iP0+1..iP0+nP of P. Res is overwritten; the caller sums it over the processes.
!   P (in) P%SB(iS)%A2(nBas(iS),>= iP0(iS)+nP(iS)); iP0(8), nP(8) (in); Res (out)

  type(JK2_Acc_Type), intent(in) :: Acc
  type(DSBA_Type), intent(in) :: P
  integer(kind=iwp), intent(in) :: iP0(8), nP(8)
  real(kind=wp), intent(out) :: Res(:)
  integer(kind=iwp) :: iJ, iK, ip, iR, j, nbp, nbq, np_, nq, nT, sp, sq, st, Stu, su, t, u
  character(len=60) :: Txt
  real(kind=wp), allocatable :: Scr(:,:)

  call mma_allocate(Scr,max(1,maxval(Acc%nBas(1:Acc%nSym))),max(1,maxval(nP(1:Acc%nSym))),Label='Scr')
  iR = 0
  do su=1,Acc%nSym
    do st=1,su
      ! classes without pairs (Lower/Diag: every sym(t) /= sym(u)) have no records
      if (Acc%nPc(st,su) == 0) cycle
      Stu = Mul(st,su)
      ip = 0
      do u=Acc%iU0(su)+1,Acc%nA(su)
        if (st /= su) then
          nT = Acc%nA(st)
        else if (Acc%Pairs == JK2_Pairs_Diag) then
          nT = 1
        else
          nT = u
        end if
        do t=1,nT
          ip = ip+1
          iJ = Acc%iJ0(st,su)+(ip-1)*Acc%nJ(Stu)
          ! J^tu(p,q)
          do sp=1,Acc%nSym
            sq = Mul(sp,Stu)
            np_ = nP(sp)
            nq = nP(sq)
            if (np_*nq == 0) cycle
            nbp = Acc%nBas(sp)
            nbq = Acc%nBas(sq)
            if (Stu == 1) then
              do j=1,np_
                call DSPMV_('U',nbp,One,Acc%JAO(iJ+Acc%iTr0(sp)+1:),P%SB(sp)%A2(:,iP0(sp)+j),1,Zero,Scr(:,j),1)
              end do
              call DGEMM_('T','N',np_,np_,nbp,One,Scr,size(Scr,1),P%SB(sp)%A2(:,iP0(sp)+1:),nbp,Zero,Res(iR+1:),np_)
            else
              ! Scr(a,q) = sum_b J(a,b) C(b,q), J stored as the block (max,min) of (sp,sq)
              if (sp > sq) then
                call DGEMM_('N','N',nbp,nq,nbq,One,Acc%JAO(iJ+Acc%iSq0(sp,Stu)+1:),nbp,P%SB(sq)%A2(:,iP0(sq)+1:),nbq,Zero,Scr, &
                            size(Scr,1))
              else
                call DGEMM_('T','N',nbp,nq,nbq,One,Acc%JAO(iJ+Acc%iSq0(sq,Stu)+1:),nbq,P%SB(sq)%A2(:,iP0(sq)+1:),nbq,Zero,Scr, &
                            size(Scr,1))
              end if
              call DGEMM_('T','N',np_,nq,nbp,One,P%SB(sp)%A2(:,iP0(sp)+1:),nbp,Scr,size(Scr,1),Zero,Res(iR+1:),np_)
            end if
            iR = iR+np_*nq
          end do
          ! K^tu(p,q): the block (a in sq, b in sp) of the slab (sq,st,su)
          do sp=1,Acc%nSym
            sq = Mul(sp,Stu)
            np_ = nP(sp)
            nq = nP(sq)
            if (np_*nq == 0) cycle
            nbp = Acc%nBas(sp)
            nbq = Acc%nBas(sq)
            iK = Acc%iK0(sq,st,su)+nbq*nbp*(ip-1)
            call DGEMM_('N','N',nbq,np_,nbp,One,Acc%KAO(iK+1:),nbq,P%SB(sp)%A2(:,iP0(sp)+1:),nbp,Zero,Scr,size(Scr,1))
            call DGEMM_('T','N',np_,nq,nbq,One,Scr,size(Scr,1),P%SB(sq)%A2(:,iP0(sq)+1:),nbq,Zero,Res(iR+1:),np_)
            iR = iR+np_*nq
          end do
        end do
      end do
    end do
  end do
  call mma_deallocate(Scr)
  if (iR /= size(Res)) then
    write(Txt,'(A,I12,A,I12)') 'size(Res) = ',size(Res),', written ',iR
    call SysAbendMsg('JK2_Tra','internal error: wrong result size',Txt)
  end if

end subroutine JK2_Tra

!***********************************************************************
subroutine JK2_Free(Acc)
! Frees the accumulators.

  type(JK2_Acc_Type), intent(inout) :: Acc

  if (allocated(Acc%JAO)) call mma_deallocate(Acc%JAO)
  if (allocated(Acc%KAO)) call mma_deallocate(Acc%KAO)
  if (allocated(Acc%Jrs)) call mma_deallocate(Acc%Jrs)
  if (allocated(Acc%Ld)) call mma_deallocate(Acc%Ld)

end subroutine JK2_Free

! Define jk2acc_mma_allo_1D, jk2acc_mma_allo_1D_lim, jk2acc_mma_free_1D
! (using _NO_GARBLE_: derived type, all members initialized or allocatable)
#define _TYPE_ type(JK2_Acc_Type)
#  define _NO_GARBLE_
#  define _SUBR_NAME_ jk2acc_mma
#  define _DIMENSIONS_ 1
#  define _DEF_LABEL_ 'jk2acc_mma'
#  include "mma_allo_template.fh"
#  undef _SUBR_NAME_
#  undef _DIMENSIONS_
#  undef _DEF_LABEL_
#  undef _NO_GARBLE_
#undef _TYPE_

end module Cho_JK2
