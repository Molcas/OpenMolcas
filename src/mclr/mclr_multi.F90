!***********************************************************************
! This file is part of OpenMolcas.                                     *
!                                                                      *
! OpenMolcas is free software; you can redistribute it and/or modify   *
! it under the terms of the GNU Lesser General Public License, v. 2.1. *
! OpenMolcas is distributed in the hope that it will be useful, but it *
! is provided "as is" and without any express or implied warranties.   *
! For more details see the full text of the license in the file        *
! LICENSE or in <http://www.gnu.org/licenses/>.                        *
!***********************************************************************

!> Multi-root response for SA-CASSCF/RASSCF: the Z-vector equations of the
!> gradients of all roots of the RLXList and of the nonadiabatic
!> couplings of every pair of them, solved together by block PCG.
!>
!> All targets share the operator A (the SA orbital-CI Hessian, TimesE2) and
!> the preconditioner, and only their right-hand sides differ, so a block of
!> search directions built from all residuals at once serves every target.
!> Preconditioned block CG with short recurrence (each new block is
!> A-orthogonalized against the previous one) and deflation of
!> near-dependent directions through the eigen-decomposition of Z^T A Z;
!> converged columns leave the block. For equal SA weights the right-hand
!> sides of the gradients satisfy sum_i w_i b_i = 0, so if the list holds
!> every weighted root one gradient follows from the others,
!> x_m = -sum_{i /= m} w_i x_i / w_m.
!>
!> The densities of every target other than the one MCLR was started for go
!> to the file of Relax_Sets, where ALASKA finds them; the current target
!> continues in WfCtl_SA from its block solution (converged at once) and is
!> added to the file by Multi_Finish after Out_Pt2.
!>
!> Used only for: SA with equal weights (InvSCF), CI response, totally
!> symmetric perturbation, no PT2, no reaction field, no CGS/GCR, no
!> two-step run. Everything else is solved one target at a time as before.
module MCLR_Multi

use Index_Functions, only: nTri_Elem
use ipPage, only: ipin, W
use MCLR_Data, only: FANCY_PRECONDITIONER, ipCI, IRLXROOT, isNAC, istate, LuTemp, NACstates, nConf1, nDens, nDensC, NSSA
use input_mclr, only: Eps, iBreak, iRoot, nIter, nRoots, PT2, TwoStep, Weight
use cgs_mod, only: CGS
use gcr_mod, only: GCR
use PCM_grad, only: do_RF
use ISRotation, only: InvSCF, ISR_Projection
use Rank0_Sync, only: Rank0_Bcast
use Relax_Sets, only: RS_Begin, RS_End, RS_Put
use ZVec_Guess, only: ZG_Active, ZG_Load, ZG_Save
use BLAS_wrappers, only: dgemm_
use LAPACK_wrappers, only: dsyev_
use stdalloc, only: mma_allocate, mma_deallocate, mma_maxDBLE
use Constants, only: Zero, One, Half
use Definitions, only: wp, iwp, u6

implicit none
private

!> The operator and preconditioner of WfCtl_SA that every target shares
!> (sizes, symmetry, ipPage handles of the work vectors, TimesE2's reco)
type Multi_Op
  integer(kind=iwp) :: iSym = 1 !< symmetry of the perturbation
  integer(kind=iwp) :: L = 0 !< length of a solution vector: nDensC orbital + nC CI
  integer(kind=iwp) :: nC = 0 !< CI part, nConf1*nRoots
  integer(kind=iwp) :: ipPre2 = 0 !< orbital preconditioner
  integer(kind=iwp) :: ipST = 0, ipS1 = 0, ipS2 = 0, ipCId = 0 !< CI work vectors (overwritten)
  real(kind=wp) :: reco = Zero !< sign argument of TimesE2
end type Multi_Op

!> a block solve wrote the sets of the other targets; Multi_Finish adds the current one
logical(kind=iwp) :: Multi_Done = .false.
!> the tag (Relax_Sets) of the target MCLR was started for
integer(kind=iwp) :: Cur_Tag(3) = 0

public :: Multi_Finish, Multi_Solve

contains

!> Solve the responses of all targets of the RLXList together, if this
!> MCLR run is one for them.
!> @param[in]    iSym    symmetry of the perturbation (only 1)
!> @param[in]    Fancy   CI preconditioner data (as in WfCtl_SA)
!> @param[in]    nFancy  size of Fancy
!> @param[in]    ipPre2  orbital preconditioner (ipPage handle)
!> @param[in]    iPre    orbital preconditioner indices
!> @param[in]    nPre_   size of iPre
!> @param[in]    ipST, ipS1, ipS2, ipCId  CI work vectors of WfCtl_SA (ipPage handles; overwritten)
!> @param[in]    reco    sign argument of TimesE2 (as in WfCtl_SA)
!> @param[in]    iDis    first free address of LuTemp
!> @param[out]   X0k, X0c  the solution of the current target (orbital, CI part)
!> @param[out]   Done    the block was solved: X0k, X0c hold the current target
subroutine Multi_Solve(iSym,Fancy,nFancy,ipPre2,iPre,nPre_,ipST,ipS1,ipS2,ipCId,reco,iDis,X0k,X0c,Done)
  integer(kind=iwp), intent(in) :: iSym, nFancy, ipPre2, nPre_, iPre(nPre_), ipST, ipS1, ipS2, ipCId, iDis
  real(kind=wp), intent(in) :: Fancy(nFancy), reco
  real(kind=wp), intent(out) :: X0k(nDensC), X0c(nConf1*nRoots)
  logical(kind=iwp), intent(out) :: Done
  integer(kind=iwp) :: i, iCur, iMiss, j, k, nApp, nB, nIt, nList, nT
  logical(kind=iwp) :: Found
  character(len=8) :: Method
  type(Multi_Op) :: Op
  integer(kind=iwp), allocatable :: Act(:), List(:), Tag(:,:), TagB(:,:)
  real(kind=wp), allocatable :: B(:,:), X(:,:), XB(:,:)

  Done = .false.
  X0k(:) = Zero
  X0c(:) = Zero
  if ((iSym /= 1) .or. PT2 .or. do_RF .or. (.not. InvSCF) .or. CGS .or. GCR .or. TwoStep) return
  call Get_cArray('Relax Method',Method,8)
  if ((Method /= 'CASSCFSA') .and. (Method /= 'GASSCFSA') .and. (Method /= 'RASSCFSA')) return
  call Qpg_iArray('Relax roots',Found,nT)
  if ((.not. Found) .or. (nT < 3)) return
  call mma_allocate(List,nT,Label='MR_List')
  call Get_iArray('Relax roots',List,nT)
  nList = List(1)
  List(1:nList) = List(2:nList+1)
  ! every listed root must be in the SA (iRoot); and the current target among the targets
  if (nList < 2) then
    call mma_deallocate(List)
    return
  end if
  do i=1,nList
    if (.not. any(iRoot(1:nRoots) == List(i))) then
      call mma_deallocate(List)
      return
    end if
  end do

  ! the targets: the gradients (Tag 0, root, 0), then the NACs (1, I, J), I > J (root numbers)
  nT = nList+nTri_Elem(nList-1)
  call mma_allocate(Tag,3,nT,Label='MR_Tag')
  k = 0
  do i=1,nList
    k = k+1
    Tag(:,k) = [0_iwp,List(i),0_iwp]
  end do
  do i=1,nList
    do j=1,nList
      if (List(i) <= List(j)) cycle
      k = k+1
      Tag(:,k) = [1_iwp,List(i),List(j)]
    end do
  end do
  call mma_deallocate(List)
  if (isNAC) then
    Cur_Tag(:) = [1_iwp,NACstates(1),NACstates(2)]
  else
    Cur_Tag(:) = [0_iwp,irlxroot,0_iwp]
  end if
  iCur = 0
  do k=1,nT
    if (all(Tag(:,k) == Cur_Tag(:))) iCur = k
  end do
  if (iCur == 0) then
    call mma_deallocate(Tag)
    return
  end if

  ! the SA invariance: with every weighted root listed, the gradient of the
  ! last weighted listed root follows from the others
  iMiss = 0
  if (all((Weight(1:nRoots) == Zero) .or. [(any(Tag(2,1:nList) == iRoot(i)),i=1,nRoots)])) then
    do k=1,nList
      if (Weight(SA_Index(Tag(2,k))) /= Zero) iMiss = k
    end do
  end if
  nB = nT-merge(1,0,iMiss > 0)
  call mma_allocate(Act,nB,Label='MR_Act')
  j = 0
  do k=1,nT
    if (k == iMiss) cycle
    j = j+1
    Act(j) = k
  end do

  Op%iSym = iSym
  Op%nC = nConf1*nRoots
  Op%L = nDensC+Op%nC
  Op%ipPre2 = ipPre2
  Op%ipST = ipST
  Op%ipS1 = ipS1
  Op%ipS2 = ipS2
  Op%ipCId = ipCId
  Op%reco = reco

  ! the right-hand sides, then back to the current target (Set_Target: only the module variables;
  ! the runfile keeps the densities of the last target)
  call mma_allocate(TagB,3,nB,Label='MR_TagB')
  TagB(:,:) = Tag(:,Act(:))
  call mma_allocate(B,Op%L,nB,Label='MR_B')
  do k=1,nB
    call Target_RHS(Op,TagB(:,k),B(:,k))
  end do
  call Set_Target(Cur_Tag)

  call mma_allocate(XB,Op%L,nB,Label='MR_XB')
  call Block_PCG(Op,nFancy,Fancy,nPre_,iPre,nB,B,TagB,XB,nIt,nApp,Found)
  call Set_Target(Cur_Tag)
  if (Found) then
    write(u6,'(6X,A,I3,A,I3,A,I5,A)') 'Multi-root response: ',nB,' right-hand sides converged in ',nIt, &
                                      ' block iterations (',nApp,' applications of the Hessian)'
    call mma_allocate(X,Op%L,nT,Label='MR_X')
    do k=1,nB
      X(:,Act(k)) = XB(:,k)
    end do
    if (iMiss > 0) then
      write(u6,'(6X,A,I3,A)') 'The gradient of root ',Tag(2,iMiss),' follows from the SA invariance'
      X(:,iMiss) = Zero
      do k=1,nList
        if (k == iMiss) cycle
        X(:,iMiss) = X(:,iMiss)-Weight(SA_Index(Tag(2,k)))*X(:,k)
      end do
      X(:,iMiss) = X(:,iMiss)/Weight(SA_Index(Tag(2,iMiss)))
    end if
    call Store_Sets(Op,iDis,nT,Tag,iCur,X)
    X0k(:) = X(1:nDensC,iCur)
    X0c(:) = X(nDensC+1:Op%L,iCur)
    call mma_deallocate(X)
    Multi_Done = .true.
    Done = .true.
  else
    write(u6,'(A)') ' MCLR_Multi: the block was not solved; the targets are solved one by one.'
    ! the runfile holds the densities of the last target: back to those of the current one, which
    ! WfCtl_SA solves now
    call Target_RHS(Op,Cur_Tag,B(:,1))
    ! (recorded only here: it makes a test of the block solver fail, the results do not show it)
    call Add_Info('MCLR_MULTI_FAILED',[One],1,0)
  end if
  call mma_deallocate(XB)
  call mma_deallocate(B)
  call mma_deallocate(TagB)
  call mma_deallocate(Act)
  call mma_deallocate(Tag)

end subroutine Multi_Solve

!> SA index of a root number (0 if the root is not in the SA).
!> @param[in] iR  root number
function SA_Index(iR) result(iS)
  integer(kind=iwp), intent(in) :: iR
  integer(kind=iwp) :: iS
  integer(kind=iwp) :: i
  iS = 0
  do i=1,nRoots
    if (iRoot(i) == iR) iS = i
  end do
end function SA_Index

!> Make a target the one MCLR works on: sets the MCLR_Data variables that
!> RHS_SA/RHS_NAC, Out_Pt2 and ZVec_Guess read (isNAC, irlxroot, istate,
!> NACstates, NSSA).
!> @param[in] T  tag of the target: (0, root, 0) gradient, (1, I, J) NAC
subroutine Set_Target(T)
  integer(kind=iwp), intent(in) :: T(3)
  if (T(1) == 0) then
    isNAC = .false.
    irlxroot = T(2)
    istate = SA_Index(T(2))
    NACstates(:) = 0
  else
    isNAC = .true.
    NACstates(:) = T(2:3)
    NSSA(1) = SA_Index(T(2))
    NSSA(2) = SA_Index(T(3))
  end if
end subroutine Set_Target

!> The right-hand side of a target (orbital part; the CI part is zero
!> without PT2), with the sign of WfCtl_SA's equations: A x = b. Makes the
!> target current (Set_Target) and puts its FockOcc, D1mo and P2mo on the
!> runfile (as RHS_SA/RHS_NAC do).
!> @param[in]  Op  shared operator data (iSym, L, ipS2 used)
!> @param[in]  T   tag of the target
!> @param[out] bk  right-hand side, length Op%L
subroutine Target_RHS(Op,T,bk)
  type(Multi_Op), intent(in) :: Op
  integer(kind=iwp), intent(in) :: T(3)
  real(kind=wp), intent(out) :: bk(Op%L)
  integer(kind=iwp) :: iS
  real(kind=wp), allocatable :: Fk(:), Sl(:,:)
  call mma_allocate(Fk,nDens,Label='MR_Fk')
  call mma_allocate(Sl,nRoots,nRoots,Label='MR_Sl')
  Fk(:) = Zero
  Sl(:,:) = Zero
  call Set_Target(T)
  call ipIn(ipCI)
  if (isNAC) then
    call RHS_NAC(Fk,Sl,Op%ipS2)
  else
    call RHS_SA(Fk,Sl,Op%ipS2)
  end if
  iS = Op%iSym
  call Compress(Fk,bk(1:nDensC),iS)
  bk(1:nDensC) = -bk(1:nDensC)
  bk(nDensC+1:Op%L) = Zero
  call mma_deallocate(Sl)
  call mma_deallocate(Fk)
end subroutine Target_RHS

!> z = M^-1 r with the preconditioner of WfCtl_SA (orbital: DMInvKap; CI:
!> DMinvCI_sa, ISR projection unless the fancy preconditioner is used).
!> @param[in]  Op      shared operator data (iSym, L, nC, ipPre2, ipST used; ipST overwritten)
!> @param[in]  nFancy  size of Fancy
!> @param[in]  Fancy   CI preconditioner data
!> @param[in]  nPre_   size of iPre
!> @param[in]  iPre    orbital preconditioner indices
!> @param[in]  rv      residual, length Op%L
!> @param[out] zv      preconditioned residual, length Op%L
subroutine Prec_Vec(Op,nFancy,Fancy,nPre_,iPre,rv,zv)
  type(Multi_Op), intent(in) :: Op
  integer(kind=iwp), intent(in) :: nFancy, nPre_, iPre(nPre_)
  real(kind=wp), intent(in) :: Fancy(nFancy), rv(Op%L)
  real(kind=wp), intent(out) :: zv(Op%L)
  integer(kind=iwp) :: iS
  real(kind=wp), allocatable :: Wt(:)
  call mma_allocate(Wt,nDens,Label='MR_Wt')
  call ipIn(Op%ipPre2)
  iS = Op%iSym
  call DMInvKap(W(Op%ipPre2)%A,iPre,rv(1:nDensC),zv(1:nDensC),Wt,iS,2_iwp)
  call mma_deallocate(Wt)
  call ipIn(Op%ipST)
  W(Op%ipST)%A(1:Op%nC) = rv(nDensC+1:Op%L)
  call DMinvCI_sa(Op%ipST,zv(nDensC+1:Op%L),Fancy)
  if (.not. FANCY_PRECONDITIONER) then
    call ipIn(ipCI)
    call ISR_Projection(W(ipCI)%A,zv(nDensC+1:Op%L))
  end if
end subroutine Prec_Vec

!> av = A v, the SA orbital-CI Hessian (TimesE2, as in WfCtl_SA).
!> @param[in]  Op  shared operator data (L, nC, ipCId, ipS1, ipS2, reco used; ipCId, ipS1, ipS2 overwritten)
!> @param[in]  v   vector, length Op%L
!> @param[out] av  A v, length Op%L
subroutine Apply_A(Op,v,av)
  type(Multi_Op), intent(in) :: Op
  real(kind=wp), intent(in) :: v(Op%L)
  real(kind=wp), intent(out) :: av(Op%L)
  real(kind=wp), allocatable :: Kin(:), Kout(:)
  call mma_allocate(Kin,nDensC,Label='MR_Kin')
  call mma_allocate(Kout,nDensC,Label='MR_Kout')
  Kin(:) = v(1:nDensC)
  call ipIn(Op%ipCId)
  W(Op%ipCId)%A(1:Op%nC) = v(nDensC+1:Op%L)
  call TimesE2(Kin,Op%ipCId,1,Op%reco,Op%ipS2,Kout,Op%ipS1)
  av(1:nDensC) = Kout(:)
  call ipIn(Op%ipS1)
  av(nDensC+1:Op%L) = W(Op%ipS1)%A(1:Op%nC)
  call mma_deallocate(Kout)
  call mma_deallocate(Kin)
end subroutine Apply_A

!> Block PCG for A X = B, all columns together. Each new block of
!> preconditioned residuals is A-orthogonalized against the previous block
!> only (short recurrence), near-dependent directions are dropped through
!> the eigen-decomposition of Z^T A Z, and every column gets the Galerkin
!> update. A need not be positive definite (RAS, excited states):
!> directions of negative curvature are kept, with P^T A P = Sgn = -1, as
!> the PCG for one target takes them with a negative step. A column is
!> converged as in WfCtl_SA's PCG (iBreak, Eps) and leaves the block.
!> Columns start from their stored solutions (ZVec_Guess) if the warm
!> start is on and the guess lowers the residual. All processes take the
!> step matrices, the convergence and the warm-start decisions of rank 0:
!> they must do the same steps.
!> @param[in]  Op      shared operator data
!> @param[in]  nFancy  size of Fancy
!> @param[in]  Fancy   CI preconditioner data
!> @param[in]  nPre_   size of iPre
!> @param[in]  iPre    orbital preconditioner indices
!> @param[in]  nB      number of columns
!> @param[in]  B       right-hand sides, Op%L x nB
!> @param[in]  TagB    tags of the columns' targets, 3 x nB (for the warm start)
!> @param[out] XB      solutions, Op%L x nB
!> @param[out] nIt     number of block iterations
!> @param[out] nApp    number of applications of A
!> @param[out] OK      all columns converged (else XB is not a solution)
subroutine Block_PCG(Op,nFancy,Fancy,nPre_,iPre,nB,B,TagB,XB,nIt,nApp,OK)
  type(Multi_Op), intent(in) :: Op
  integer(kind=iwp), intent(in) :: nFancy, nPre_, iPre(nPre_), nB, TagB(3,nB)
  real(kind=wp), intent(in) :: Fancy(nFancy), B(Op%L,nB)
  real(kind=wp), intent(out) :: XB(Op%L,nB)
  integer(kind=iwp), intent(out) :: nIt, nApp
  logical(kind=iwp), intent(out) :: OK
  integer(kind=iwp) :: Info, it, j, k, L, m, MaxMem, nA, nNew, nWork
  real(kind=wp) :: Dlt, Thr, Wq1(1)
  logical(kind=iwp) :: Warm
  real(kind=wp), allocatable :: AP(:,:), AZ(:,:), C(:,:), Del0(:), Ev(:), G(:,:), Gs(:,:), P(:,:), R(:,:), Sgn(:), Wq(:), Xs0(:), &
                                Z(:,:)
  logical(kind=iwp), allocatable :: Conv(:)

  OK = .false.
  nIt = 0
  nApp = 0
  XB(:,:) = Zero
  L = Op%L
  ! R, Z, AZ, P, AP of the block (and B, XB of the caller)
  ! (the smallest free memory of all processes: they decide alike)
  call mma_maxDBLE(MaxMem)
  call GAIGOP_SCAL(MaxMem,'min')
  if (real(5*nB,kind=wp)*real(L,kind=wp) > 0.8_wp*real(MaxMem,kind=wp)) then
    write(u6,'(A)') ' MCLR_Multi: not enough memory for the block.'
    return
  end if
  call mma_allocate(R,L,nB,Label='MR_R')
  call mma_allocate(Z,L,nB,Label='MR_Z')
  call mma_allocate(AZ,L,nB,Label='MR_AZ')
  call mma_allocate(P,L,nB,Label='MR_P')
  call mma_allocate(AP,L,nB,Label='MR_AP')
  call mma_allocate(Del0,nB,Label='MR_Del0')
  call mma_allocate(Conv,nB,Label='MR_Conv')
  call mma_allocate(Sgn,nB,Label='MR_Sgn')
  R(:,:) = B(:,:)
  ! warm start of each column from its stored solution (geometry loops, MD)
  if (ZG_Active()) then
    call mma_allocate(Xs0,nRoots**2,Label='MR_Xs0')
    do k=1,nB
      call Set_Target(TagB(:,k))
      call ipIn(ipCI)
      call ZG_Load(XB(1:nDensC,k),XB(nDensC+1:L,k),Xs0,W(ipCI)%A,Warm)
      if (.not. Warm) cycle
      call Apply_A(Op,XB(:,k),Z(:,k))
      nApp = nApp+1
      Z(:,k) = B(:,k)-Z(:,k)
      Warm = norm2(Z(:,k)) < norm2(B(:,k))
      call Rank0_Bcast(Warm)
      if (Warm) then
        R(:,k) = Z(:,k)
      else
        XB(:,k) = Zero
      end if
    end do
    call mma_deallocate(Xs0)
  end if
  Conv(:) = .false.
  m = 0
  do it=1,nIter
    ! preconditioned residuals of the active columns, and the convergence test
    nA = 0
    do k=1,nB
      if (Conv(k)) cycle
      call Prec_Vec(Op,nFancy,Fancy,nPre_,iPre,R(:,k),Z(:,nA+1))
      Dlt = dot_product(R(:,k),Z(:,nA+1))
      if (it == 1) Del0(k) = Dlt
      select case (iBreak)
        case (2)
          Conv(k) = norm2(R(:,k)) < abs(Eps)
        case default
          ! (WfCtl_SA's default test uses only delta, too)
          Conv(k) = (abs(Dlt) < abs(Eps**2*Del0(k))) .or. (Dlt == Zero)
      end select
      call Rank0_Bcast(Conv(k))
      if (.not. Conv(k)) nA = nA+1
    end do
    if (nA == 0) then
      OK = .true.
      nIt = it-1
      exit
    end if
    ! A-orthogonal to the previous block (twice, for rounding)
    if (m > 0) then
      call mma_allocate(Gs,m,nA,Label='MR_Gs')
      do j=1,2
        call dgemm_('T','N',m,nA,L,One,AP,L,Z,L,Zero,Gs,m)
        call Rank0_Bcast(Gs)
        do k=1,nA
          Gs(:,k) = Sgn(1:m)*Gs(:,k)
        end do
        call dgemm_('N','N',L,nA,m,-One,P,L,Gs,m,One,Z,L)
      end do
      call mma_deallocate(Gs)
    end if
    do k=1,nA
      call Apply_A(Op,Z(:,k),AZ(:,k))
    end do
    nApp = nApp+nA
    ! A-orthonormal new directions, near-dependent ones dropped
    call mma_allocate(G,nA,nA,Label='MR_G')
    call mma_allocate(Ev,nA,Label='MR_Ev')
    call dgemm_('T','N',nA,nA,L,One,Z,L,AZ,L,Zero,G,nA)
    G(:,:) = Half*(G(:,:)+transpose(G(:,:)))
    call dsyev_('V','L',nA,G,nA,Ev,Wq1,-1_iwp,Info)
    nWork = int(Wq1(1),kind=iwp)
    call mma_allocate(Wq,nWork,Label='MR_Wq')
    call dsyev_('V','L',nA,G,nA,Ev,Wq,nWork,Info)
    call mma_deallocate(Wq)
    call Rank0_Bcast(G)
    call Rank0_Bcast(Ev)
    Thr = 1.0e-12_wp*maxval(abs(Ev))
    nNew = 0
    do j=1,nA
      if (abs(Ev(j)) <= Thr) cycle
      nNew = nNew+1
      G(:,nNew) = G(:,j)/sqrt(abs(Ev(j)))
      Sgn(nNew) = sign(One,Ev(j))
    end do
    m = nNew
    if (m > 0) then
      call dgemm_('N','N',L,m,nA,One,Z,L,G,nA,Zero,P,L)
      call dgemm_('N','N',L,m,nA,One,AZ,L,G,nA,Zero,AP,L)
      ! Galerkin update of every column
      call mma_allocate(C,m,nB,Label='MR_C')
      call dgemm_('T','N',m,nB,L,One,P,L,R,L,Zero,C,m)
      call Rank0_Bcast(C)
      do k=1,nB
        C(:,k) = Sgn(1:m)*C(:,k)
      end do
      call dgemm_('N','N',L,nB,m,One,P,L,C,m,One,XB,L)
      call dgemm_('N','N',L,nB,m,-One,AP,L,C,m,One,R,L)
      call mma_deallocate(C)
    end if
    call mma_deallocate(G)
    call mma_deallocate(Ev)
    if (m == 0) exit
  end do
  call mma_deallocate(Sgn)
  call mma_deallocate(Conv)
  call mma_deallocate(Del0)
  call mma_deallocate(AP)
  call mma_deallocate(P)
  call mma_deallocate(AZ)
  call mma_deallocate(Z)
  call mma_deallocate(R)
end subroutine Block_PCG

!> The densities of every target except the current one, to the runfile
!> (Out_Pt2) and from there to the file of Relax_Sets (and to ZVec_Guess if
!> the warm start is on); then the current target's RHS data back on the
!> runfile.
!> @param[in] Op    shared operator data
!> @param[in] iDis  first free address of LuTemp (scratch for Out_Pt2's input)
!> @param[in] nT    number of targets
!> @param[in] Tag   tags of the targets, 3 x nT
!> @param[in] iCur  the current target (index in Tag)
!> @param[in] X     solutions of all targets, Op%L x nT
subroutine Store_Sets(Op,iDis,nT,Tag,iCur,X)
  type(Multi_Op), intent(in) :: Op
  integer(kind=iwp), intent(in) :: iDis, nT, Tag(3,nT), iCur
  real(kind=wp), intent(in) :: X(Op%L,nT)
  integer(kind=iwp) :: iCIDisp(1), iDisk, iKapDisp(1), k
  real(kind=wp), allocatable :: bk(:), Xk(:), Xs(:)
  call mma_allocate(bk,Op%L,Label='MR_bk')
  ! (the buffers of dDaFile and ZG_Save are not intent(in))
  call mma_allocate(Xk,Op%L,Label='MR_Xk')
  call mma_allocate(Xs,nRoots**2,Label='MR_Xs')
  Xs(:) = Zero
  call RS_Begin()
  do k=1,nT
    if (k == iCur) cycle
    ! the target's RHS data on the runfile (FockOcc, D1mo, P2mo, MCLRDENS)
    call Target_RHS(Op,Tag(:,k),bk)
    Xk(:) = X(:,k)
    iDisk = iDis
    iKapDisp(1) = iDisk
    call dDaFile(LuTemp,1,Xk(1:nDensC),nDensC,iDisk)
    iCIDisp(1) = iDisk
    call dDaFile(LuTemp,1,Xk(nDensC+1:Op%L),Op%nC,iDisk)
    call Out_Pt2(iKapDisp,iCIDisp)
    call RS_Put(Tag(:,k))
    if (ZG_Active()) then
      call ipIn(ipCI)
      call ZG_Save(Xk(1:nDensC),Xk(nDensC+1:Op%L),Xs,W(ipCI)%A)
    end if
  end do
  ! the current target again
  call Target_RHS(Op,Tag(:,iCur),bk)
  call mma_deallocate(Xs)
  call mma_deallocate(Xk)
  call mma_deallocate(bk)
end subroutine Store_Sets

!> After Out_Pt2 of the current target: add its set and close the file.
subroutine Multi_Finish()
  if (.not. Multi_Done) return
  call RS_Put(Cur_Tag)
  call RS_End()
  Multi_Done = .false.
end subroutine Multi_Finish

end module MCLR_Multi
