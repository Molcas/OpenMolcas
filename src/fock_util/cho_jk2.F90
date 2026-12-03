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
! J^ut = J^tu and K^ut(p,q) = K^tu(q,p), so only pairs t <= u are stored.
!
! Pairs (selector Pairs), with a range of u per irrep: u = iU0+1..nA (iU0 = 0: all u; the
! orbitals 1..nA of A are used, t runs from 1):
!   JK2_Pairs_Lower  t <= u, sym(t) = sym(u)   (all pairs of one irrep with u in the range)
!   JK2_Pairs_Diag   t = u
!   JK2_Pairs_All    t <= u for all irreps, also sym(t) /= sym(u): RESERVED (SO-SCI), not
!                    implemented (JK2_Size = -1, Fock_Build returns Fock_ErrInput)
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
! Symmetry: the code handles nSym > 1 (Lower/Diag), but only C1 is tested (MCLR with Cholesky
! is C1 only); the symmetry test comes with the first user with nSym > 1 (SO-SCI).
!
! Memory: JK2_Size (result) and JK2_Work (accumulators); a caller and the backend size them
! against Fock_JK2_MemFrac of the free memory (module Fock_Types). Work (JK2_Work): per pair the
! AO matrices J^tu(a,b) (TRI per irrep) and K^tu(a,b) (square per irrep), accumulated over all
! vectors and transformed to the MO basis at the end (JK2_Tra); per reduced set J^tu in reduced
! storage and the rows Ld of the batch.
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

! the accumulators of one Ext_IntJK2 request (see the module header)
type JK2_Acc_Type
  integer(kind=iwp) :: nSym = 0, Pairs = 0
  integer(kind=iwp) :: nA(8) = 0, iU0(8) = 0, nBas(8) = 0
  integer(kind=iwp) :: nPr(8) = 0                 ! pairs with sym(t) = sym(u) = iS
  integer(kind=iwp) :: iPr0(8) = 0                ! offset of the pairs of irrep iS
  integer(kind=iwp) :: nPrT = 0                   ! all pairs
  integer(kind=iwp) :: iTr0(8) = 0, nTrT = 0      ! offset of irrep iS in a TRI AO matrix, its size
  integer(kind=iwp) :: iK0(8,8) = 0               ! offset of the K block (sym(a) = s, sym(t) = st) in KAO
  real(kind=wp), allocatable :: JAO(:,:)          ! J^tu(ab) TRI AO, (nTrT,nPrT)
  real(kind=wp), allocatable :: KAO(:)            ! K^tu(a,b) per (s,st): (nBas(s),nBas(s),nPr(st))
  real(kind=wp), allocatable :: Jrs(:,:)          ! J^tu in reduced storage of the current reduced set
  real(kind=wp), allocatable :: Ld(:,:)           ! L(tu,J) of the stored pairs of one irrep and batch, (max nPr,nVec)
end type JK2_Acc_Type

! mma_allocate/mma_deallocate for arrays of JK2_Acc_Type (template at the end)
interface mma_allocate
  module procedure :: jk2acc_mma_allo_1D, jk2acc_mma_allo_1D_lim
end interface
interface mma_deallocate
  module procedure :: jk2acc_mma_free_1D
end interface

public :: JK2_Acc_Type, JK2_AccJ, JK2_AccK, JK2_Free, JK2_Init, JK2_Pairs_All, JK2_Pairs_Diag, JK2_Pairs_Lower, JK2_RS_Begin, &
          JK2_RS_End, JK2_Size, JK2_Tra, JK2_Work, mma_allocate, mma_deallocate

contains

!***********************************************************************
function JK2_nPair(Pairs,n,iU0)
! Number of stored pairs of one irrep with n orbitals and u = iU0+1..n (Lower: t <= u; Diag: t = u).

  integer(kind=iwp) :: JK2_nPair
  integer(kind=iwp), intent(in) :: Pairs, n, iU0

  if (Pairs == JK2_Pairs_Diag) then
    JK2_nPair = n-iU0
  else
    JK2_nPair = nTri_Elem(n)-nTri_Elem(iU0)
  end if

end function JK2_nPair

!***********************************************************************
function JK2_Size(nSym,Pairs,nA,iU0,nP)
! Size of the result for nA(iS) orbitals t, u (u > iU0(iS)) and nP(iS) orbitals p, q per irrep;
! -1 for a Pairs value that is not implemented or a range outside 0 <= iU0 <= nA.

  integer(kind=iwp) :: JK2_Size
  integer(kind=iwp), intent(in) :: nSym, Pairs, nA(8), iU0(8), nP(8)
  integer(kind=iwp) :: iS, nRec

  if (((Pairs /= JK2_Pairs_Lower) .and. (Pairs /= JK2_Pairs_Diag)) .or. any(iU0(1:nSym) < 0) .or. &
      any(iU0(1:nSym) > nA(1:nSym))) then
    JK2_Size = -1
    return
  end if
  nRec = 2*sum(nP(1:nSym)**2) ! record of a pair with sym(t) = sym(u)
  JK2_Size = 0
  do iS=1,nSym
    JK2_Size = JK2_Size+JK2_nPair(Pairs,nA(iS),iU0(iS))*nRec
  end do

end function JK2_Size

!***********************************************************************
function JK2_Work(nSym,Pairs,nA,iU0,nBas)
! Words of the AO accumulators JAO and KAO (held over the whole vector pass); the reduced-set
! accumulator Jrs (nRS per pair) comes in addition, per reduced set (in the backend's batch sizing).

  integer(kind=iwp) :: JK2_Work
  integer(kind=iwp), intent(in) :: nSym, Pairs, nA(8), iU0(8), nBas(8)
  integer(kind=iwp) :: iS, nPrT

  nPrT = 0
  do iS=1,nSym
    nPrT = nPrT+JK2_nPair(Pairs,nA(iS),iU0(iS))
  end do
  JK2_Work = nPrT*(sum(nTri_Elem(nBas(1:nSym)))+sum(nBas(1:nSym)**2))

end function JK2_Work

!***********************************************************************
subroutine JK2_Init(Acc,nSym,Pairs,nA,iU0,nBas)
! Sets the dimensions and allocates the AO accumulators, zeroed (on every process: each one adds
! its own vectors, JK2_Tra's caller sums the results over the processes).
!   Acc (out); nSym, Pairs, nA(8), iU0(8), nBas(8) (in)

  type(JK2_Acc_Type), intent(out) :: Acc
  integer(kind=iwp), intent(in) :: nSym, Pairs, nA(8), iU0(8), nBas(8)
  integer(kind=iwp) :: iK, iS, iT, st

  Acc%nSym = nSym
  Acc%Pairs = Pairs
  Acc%nA(1:nSym) = nA(1:nSym)
  Acc%iU0(1:nSym) = iU0(1:nSym)
  Acc%nBas(1:nSym) = nBas(1:nSym)
  Acc%nPrT = 0
  iT = 0
  do iS=1,nSym
    Acc%nPr(iS) = JK2_nPair(Pairs,nA(iS),iU0(iS))
    Acc%iPr0(iS) = Acc%nPrT
    Acc%nPrT = Acc%nPrT+Acc%nPr(iS)
    Acc%iTr0(iS) = iT
    iT = iT+nTri_Elem(nBas(iS))
  end do
  Acc%nTrT = iT
  iK = 0
  do st=1,nSym
    do iS=1,nSym
      Acc%iK0(iS,st) = iK
      iK = iK+nBas(iS)**2*Acc%nPr(st)
    end do
  end do
  call mma_allocate(Acc%JAO,Acc%nTrT,Acc%nPrT,Label='JK2_JAO')
  call mma_allocate(Acc%KAO,iK,Label='JK2_KAO')
  Acc%JAO(:,:) = Zero
  Acc%KAO(:) = Zero

end subroutine JK2_Init

!***********************************************************************
subroutine JK2_RS_Begin(Acc,nRS,nVec)
! Allocates (zeroed) the reduced-storage accumulator of J for a reduced set of dimension nRS and
! batches of at most nVec vectors (vector symmetry 1 only), and the scratch Ld.

  type(JK2_Acc_Type), intent(inout) :: Acc
  integer(kind=iwp), intent(in) :: nRS, nVec

  call mma_allocate(Acc%Jrs,nRS,Acc%nPrT,Label='JK2_Jrs')
  Acc%Jrs(:,:) = Zero
  call mma_allocate(Acc%Ld,max(1,maxval(Acc%nPr(1:Acc%nSym))),nVec,Label='JK2_Ld')

end subroutine JK2_RS_Begin

!***********************************************************************
subroutine JK2_AccJ(Acc,Lrs,Lxy,JNUM)
! J^tu(rs) += sum_J L(rs,J) L(tu,J) for the JNUM vectors of symmetry 1 of one batch.
!   Lrs (in)  L(rs,J) of the current reduced set (nRS x >= JNUM)
!   Lxy (in)  L(tu,J), SBA iSwap = 5 (column-wise upper triangle: (t,u), t <= u, at
!             nTri(u-1)+t = the pair order; the pairs u > iU0 start at nTri(iU0)+1), from
!             LK_Act_Vecs; the stored rows are copied to Ld (contiguous, ld = size(Ld,1))

  type(JK2_Acc_Type), intent(inout) :: Acc
  real(kind=wp), intent(in) :: Lrs(:,:)
  type(SBA_Type), intent(in) :: Lxy
  integer(kind=iwp), intent(in) :: JNUM
  integer(kind=iwp) :: iS, jv, n, nRS, t

  nRS = size(Lrs,1)
  if ((nRS < 1) .or. (JNUM < 1)) return
  do iS=1,Acc%nSym
    n = Acc%nA(iS)
    if (Acc%nPr(iS) == 0) cycle
    ! the rows of Lxy of the stored pairs (Diag: (u,u); Lower: nTri(iU0)+1..nTri(n)), u > iU0
    do jv=1,JNUM
      if (Acc%Pairs == JK2_Pairs_Diag) then
        do t=Acc%iU0(iS)+1,n
          Acc%Ld(t-Acc%iU0(iS),jv) = Lxy%SB(iS)%A2(nTri_Elem(t),jv)
        end do
      else
        Acc%Ld(1:Acc%nPr(iS),jv) = Lxy%SB(iS)%A2(nTri_Elem(Acc%iU0(iS))+1:nTri_Elem(n),jv)
      end if
    end do
    call DGEMM_('N','T',nRS,Acc%nPr(iS),JNUM,One,Lrs,nRS,Acc%Ld,size(Acc%Ld,1),One,Acc%Jrs(:,Acc%iPr0(iS)+1:),nRS)
  end do

end subroutine JK2_AccJ

!***********************************************************************
subroutine JK2_RS_End(Acc,iLoc)
! Adds J^tu of the current reduced set (at iLoc) to the AO accumulator and frees Jrs.

  type(JK2_Acc_Type), target, intent(inout) :: Acc
  integer(kind=iwp), intent(in) :: iLoc
  integer(kind=iwp) :: ip, irc, nRS
  character(len=40) :: Txt
  type(DSBA_Type) :: Tmp(1)

  nRS = size(Acc%Jrs,1)
  do ip=1,Acc%nPrT
    call Allocate_DT(Tmp(1),Acc%nBas,Acc%nBas,Acc%nSym,aCase='TRI',Ref=Acc%JAO(:,ip))
    call swap_rs2full(irc,iLoc,nRS,1,1,Tmp,Acc%Jrs(:,ip),.true.)
    call Deallocate_DT(Tmp(1))
    if (irc /= 0) then
      write(Txt,'(A,I6)') 'rc = ',irc
      call SysAbendMsg('JK2_RS_End','swap_rs2full failed',Txt)
    end if
  end do
  call mma_deallocate(Acc%Jrs)
  if (allocated(Acc%Ld)) call mma_deallocate(Acc%Ld)

end subroutine JK2_RS_End

!***********************************************************************
subroutine JK2_AccK(Acc,Lat,JSYM,JNUM)
! K^tu(a,b) += sum_J L(a u,J) L(b t,J) for t <= u (u > iU0), the JNUM vectors of symmetry JSYM of
! one batch. With sym(t) = sym(u) = st, a and b are both in irrep s = Mul(st,JSYM), and
! JSYM = Mul(s,st) is the vector symmetry. For each u ONE DGEMM over the vectors gives all t = 1..u:
!   K(a,(b,t)) += Lat(a,u,J) Lat(b,t,J)^T,  M = nBas(s), N = nBas(s)*u, inner JNUM,
!   lda = ldb = nBas(s)*nA(st)  (Lat(:,u,:) and the rows (b,t), t = 1..u, of Lat(:,:,:))
! which are the consecutive nBas(s)^2 blocks of the pairs (1,u)..(u,u) (Diag: N = nBas(s), t = u).
! The operands are passed as sections of Lat%SB(s)%A1 that run to its end (DGEMM reads beyond
! the first column).
!   Lat (in)  L(a,t,J), SBA iSwap = 1 (Lat%SB(s)%A3(a,t,J), a in s), from LK_Act_Vecs

  type(JK2_Acc_Type), intent(inout) :: Acc
  type(SBA_Type), intent(in) :: Lat
  integer(kind=iwp), intent(in) :: JSYM, JNUM
  integer(kind=iwp) :: iOff, ld, n, nb, s, st, u

  if (JNUM < 1) return
  do s=1,Acc%nSym
    st = Mul(s,JSYM)
    n = Acc%nA(st)
    nb = Acc%nBas(s)
    if ((Acc%nPr(st) == 0) .or. (nb == 0)) cycle
    ld = nb*n
    do u=Acc%iU0(st)+1,n
      if (Acc%Pairs == JK2_Pairs_Diag) then
        iOff = Acc%iK0(s,st)+nb*nb*(u-1-Acc%iU0(st))
        call DGEMM_('N','T',nb,nb,JNUM,One,Lat%SB(s)%A1(nb*(u-1)+1:),ld,Lat%SB(s)%A1(nb*(u-1)+1:),ld,One,Acc%KAO(iOff+1:),nb)
      else
        iOff = Acc%iK0(s,st)+nb*nb*(nTri_Elem(u-1)-nTri_Elem(Acc%iU0(st)))
        call DGEMM_('N','T',nb,nb*u,JNUM,One,Lat%SB(s)%A1(nb*(u-1)+1:),ld,Lat%SB(s)%A1,ld,One,Acc%KAO(iOff+1:),nb)
      end if
    end do
  end do

end subroutine JK2_AccK

!***********************************************************************
subroutine JK2_Tra(Acc,P,iP0,nP,Res)
! MO transformation of the AO accumulators into Res (layout of the module header):
!   J(p,q) = sum_ab C(a,p) J(a,b) C(b,q),  K(p,q) = sum_ab C(a,q) K(a,b) C(b,p)  [= (pt|qu)]
! with C = columns iP0+1..iP0+nP of P. Res is overwritten; the caller sums it over the processes.
!   P (in) P%SB(iS)%A2(nBas(iS),>= iP0(iS)+nP(iS)); iP0(8), nP(8) (in); Res (out)

  type(JK2_Acc_Type), intent(in) :: Acc
  type(DSBA_Type), intent(in) :: P
  integer(kind=iwp), intent(in) :: iP0(8), nP(8)
  real(kind=wp), intent(out) :: Res(:)
  integer(kind=iwp) :: ip, iPr, iR, iS, j, kp, nb, np_, st
  character(len=60) :: Txt
  real(kind=wp), allocatable :: Scr(:,:)

  call mma_allocate(Scr,maxval(Acc%nBas(1:Acc%nSym)),max(1,maxval(nP(1:Acc%nSym))),Label='Scr')
  iR = 0
  do st=1,Acc%nSym
    do iPr=1,Acc%nPr(st)
      ip = Acc%iPr0(st)+iPr
      ! J^tu(p,q), sym(q) = sym(p)
      do iS=1,Acc%nSym
        nb = Acc%nBas(iS)
        np_ = nP(iS)
        if (np_ == 0) cycle
        do j=1,np_
          call DSPMV_('U',nb,One,Acc%JAO(Acc%iTr0(iS)+1:,ip),P%SB(iS)%A2(:,iP0(iS)+j),1,Zero,Scr(:,j),1)
        end do
        call DGEMM_('T','N',np_,np_,nb,One,Scr,size(Scr,1),P%SB(iS)%A2(:,iP0(iS)+1:),nb,Zero,Res(iR+1:),np_)
        iR = iR+np_**2
      end do
      ! K^tu(p,q), sym(q) = sym(p): the block (s = sym(p), st) of pair iPr
      do iS=1,Acc%nSym
        nb = Acc%nBas(iS)
        np_ = nP(iS)
        if (np_ == 0) cycle
        kp = Acc%iK0(iS,st)+nb*nb*(iPr-1)
        call DGEMM_('N','N',nb,np_,nb,One,Acc%KAO(kp+1:),nb,P%SB(iS)%A2(:,iP0(iS)+1:),nb,Zero,Scr,size(Scr,1))
        call DGEMM_('T','N',np_,np_,nb,One,Scr,size(Scr,1),P%SB(iS)%A2(:,iP0(iS)+1:),nb,Zero,Res(iR+1:),np_)
        iR = iR+np_**2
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
