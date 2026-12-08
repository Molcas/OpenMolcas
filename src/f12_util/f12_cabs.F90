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
!
! Construction of the complementary auxiliary basis set (CABS), per
! irrep, from the union (OBS+ABS) overlap matrix (Valeev, CPL 395, 190
! (2004)):
!
!   1. RI space: canonical orthonormalization of the union basis,
!        S_U = U diag(lambda) U^T,  X = U lambda^(-1/2)  (lambda > ThrLD)
!   2. OBS:  Y = V mu^(-1/2) from S_OO (mu > ThrLD)
!   3. M = X^T S_U(:,OBS) Y  (columns orthonormal if OBS lies in the RI
!      space); SVD  M = W Sigma Z^T. The first rank(OBS) columns of W
!      span the OBS, the remaining ones the CABS:
!        C_CABS = X W(:,nO+1:nRI)
!
! C(nUT,nCABS) holds the CABS in the union AO (SO) basis, block
! diagonal by irrep; nCABS(j) per irrep. SigMin returns the smallest
! singular value of M (should be 1: OBS contained in the RI space),
! LamMin the smallest union-overlap eigenvalue kept (conditioning: the
! CABS is accurate to about epsilon/LamMin).

module F12_CABS

use F12_Union, only: iOffU, nB, nIrr, nU, nUT
use Rank0_Sync, only: Rank0_Bcast
use BLAS_wrappers, only: dgemm_
use LAPACK_wrappers, only: dgesvd_, dsyev_
use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Zero, One
use Definitions, only: wp, iwp, u6

implicit none
private

! CABS per irrep j: nCABS(j) vectors starting at column iOffC(j)+1 of CCABS,
! nCABST in total; nRI(j): dimension of the RI (union) space kept
integer(kind=iwp) :: iOffC(0:7) = 0, nCABS(0:7) = 0, nCABST = 0, nRI(0:7) = 0
! CCABS(nUT,nCABST): the CABS in the union SO basis (F12_Union indexing)
real(kind=wp), allocatable :: CCABS(:,:)

! work type of F12_Make_CABS: CABS block C(nU(j),nCABS(j)) of one irrep j
type :: Blk
  real(kind=wp), allocatable :: C(:,:)
end type Blk

public :: CCABS, F12_CABS_Free, F12_DGEMM, F12_Make_CABS, F12_Syev, iOffC, nCABS, nCABST, nRI

contains

! SU: union overlap (input); ThrLD: linear-dependence threshold on the
! eigenvalues of S_U and S_OO; SigMin, SigMax, LamMin: diagnostics (see the
! module header); result in CCABS, nCABS, iOffC, nRI
subroutine F12_Make_CABS(SU,ThrLD,SigMin,SigMax,LamMin)

  real(kind=wp), intent(in) :: SU(nUT,nUT), ThrLD
  real(kind=wp), intent(out) :: SigMin, SigMax, LamMin
  integer(kind=iwp) :: j, n, nO, nOr, nRj, o
  real(kind=wp) :: Lam
  type(Blk) :: Cj(0:7)
  real(kind=wp), allocatable :: M(:,:), Sig(:), SUO(:,:), Tmp(:,:), Wm(:,:), X(:,:), Y(:,:)

  SigMin = huge(One)
  LamMin = huge(One)
  SigMax = Zero
  nCABST = 0
  do j=0,nIrr-1
    n = nU(j)
    o = iOffU(j)
    nO = nB(j)
    nCABS(j) = 0
    nRI(j) = 0
    if (n == 0) cycle
    ! 1. orthonormal RI space
    call SymOrth(SU(o+1:o+n,o+1:o+n),ThrLD,X,nRj,Lam)
    LamMin = min(LamMin,Lam)
    nRI(j) = nRj
    ! 2. orthonormal OBS
    if (nO > 0) then
      call SymOrth(SU(o+1:o+nO,o+1:o+nO),ThrLD,Y,nOr,Lam)
    else
      nOr = 0
    end if
    if (nOr > nRj) then
      write(u6,*) 'F12_Make_CABS: rank(OBS) > rank(RI) in irrep',j+1,nOr,nRj
      call Abend()
    end if
    call mma_allocate(Cj(j)%C,n,nRj-nOr,label='CABSj')
    if (nOr > 0) then
      ! 3. M = X^T S_U(:,OBS) Y and its SVD
      call mma_allocate(M,nRj,nOr,label='M')
      call mma_allocate(SUO,n,nO,label='SUO')
      call mma_allocate(Tmp,n,nOr,label='Tmp')
      SUO(:,:) = SU(o+1:o+n,o+1:o+nO)
      call F12_DGEMM('N','N',SUO,Y,Tmp)
      call F12_DGEMM('T','N',X,Tmp,M)
      call mma_deallocate(SUO)
      call mma_deallocate(Tmp)
      call SVD_Left(M,nRj,nOr,Wm,Sig)
      SigMin = min(SigMin,minval(Sig))
      SigMax = max(SigMax,maxval(Sig))
      call F12_DGEMM('N','N',X,Wm(:,nOr+1:nRj),Cj(j)%C)
      call mma_deallocate(M)
      call mma_deallocate(Wm)
      call mma_deallocate(Sig)
      call mma_deallocate(Y)
    else
      Cj(j)%C(:,:) = X(:,:)
    end if
    call mma_deallocate(X)
    nCABS(j) = nRj-nOr
    iOffC(j) = nCABST
    nCABST = nCABST+nCABS(j)
  end do

  if (allocated(CCABS)) call mma_deallocate(CCABS)
  call mma_allocate(CCABS,nUT,max(nCABST,1),label='CCABS')
  CCABS(:,:) = Zero
  do j=0,nIrr-1
    if (nU(j) == 0) cycle
    CCABS(iOffU(j)+1:iOffU(j)+nU(j),iOffC(j)+1:iOffC(j)+nCABS(j)) = Cj(j)%C(1:nU(j),1:nCABS(j))
    call mma_deallocate(Cj(j)%C)
  end do

end subroutine F12_Make_CABS

! Canonical orthonormalization: X = U lambda^(-1/2) for lambda > Thr
! A(n,n): metric (assumed shape: callers pass irrep blocks of a larger
! matrix, which are copied into U here without an array temporary)
subroutine SymOrth(A,Thr,X,nKeep,LamMin)

  real(kind=wp), intent(in) :: A(:,:), Thr
  real(kind=wp), allocatable, intent(out) :: X(:,:)
  integer(kind=iwp), intent(out) :: nKeep
  real(kind=wp), intent(out) :: LamMin
  integer(kind=iwp) :: i, k, n
  real(kind=wp), allocatable :: U(:,:), W(:)

  n = size(A,1,kind=iwp)
  call mma_allocate(U,n,n,label='U')
  call mma_allocate(W,n,label='W')
  U(:,:) = A(:,:)
  call F12_Syev(U,W)
  nKeep = count(W(:) > Thr,kind=iwp)
  LamMin = minval(W(:),mask=W(:) > Thr)
  call mma_allocate(X,n,nKeep,label='X')
  k = 0
  do i=1,n
    if (W(i) > Thr) then
      k = k+1
      X(:,k) = U(:,i)/sqrt(W(i))
    end if
  end do
  call mma_deallocate(U)
  call mma_deallocate(W)

end subroutine SymOrth

! Full left singular vectors W(m,m) and singular values Sig(min(m,n))
subroutine SVD_Left(A,m,n,W,Sig)

  integer(kind=iwp), intent(in) :: m, n
  real(kind=wp), intent(in) :: A(m,n)
  real(kind=wp), allocatable, intent(out) :: W(:,:), Sig(:)
  integer(kind=iwp) :: info, lWork
  real(kind=wp) :: Vt(1,1), wq(1)
  real(kind=wp), allocatable :: B(:,:), Work(:)

  call mma_allocate(B,m,n,label='B')
  call mma_allocate(W,m,m,label='Wsvd')
  call mma_allocate(Sig,min(m,n),label='Sig')
  B(:,:) = A(:,:)
  call dgesvd_('A','N',m,n,B,m,Sig,W,m,Vt,1,wq,-1,info)
  lWork = int(wq(1),kind=iwp)
  call mma_allocate(Work,lWork,label='Work')
  call dgesvd_('A','N',m,n,B,m,Sig,W,m,Vt,1,Work,lWork,info)
  if (info /= 0) then
    write(u6,*) 'SVD_Left: dgesvd failed, info=',info
    call Abend()
  end if
  call mma_deallocate(Work)
  ! MPI: rank 0's vectors on all processes (as in F12_Syev; the singular
  ! values of the OBS part are all 1, so W is defined only up to rotations)
  call Rank0_Bcast(W)
  call Rank0_Bcast(Sig)
  call mma_deallocate(B)

end subroutine SVD_Left

! Eigenvalues W(n) (ascending) and eigenvectors of the symmetric matrix
! A(n,n) (LAPACK dsyev; A is overwritten by the eigenvectors, by columns).
! MPI: rank 0's result on all processes (Rank0_Sync). The replicated F12
! steps diagonalize on every process; in a degenerate subspace (symmetry,
! separated fragments, all-equal singular values) the eigenvectors of
! different processes may differ by a rotation, not by round-off, and the
! distributed steps that sum partial results need identical vectors (and
! identical counts of the values kept by a threshold).
subroutine F12_Syev(A,W)

  real(kind=wp), contiguous, intent(inout) :: A(:,:)
  real(kind=wp), contiguous, intent(out) :: W(:)
  integer(kind=iwp) :: info, lWork, n
  real(kind=wp) :: wq(1)
  real(kind=wp), allocatable :: Work(:)

  n = size(W,kind=iwp)
  if ((size(A,1,kind=iwp) /= n) .or. (size(A,2,kind=iwp) /= n)) &
    call SysAbendMsg('F12_Syev','inconsistent dimensions','A must be n x n, n = size(W)')
  if (n == 0) return
  call dsyev_('V','U',n,A,n,W,wq,-1,info)
  lWork = max(1,int(wq(1),kind=iwp))
  call mma_allocate(Work,lWork,label='SyevWork')
  call dsyev_('V','U',n,A,n,W,Work,lWork,info)
  call mma_deallocate(Work)
  if (info /= 0) call SysAbendMsg('F12_Syev','dsyev failed',' ')
  call Rank0_Bcast(A)
  call Rank0_Bcast(W)

end subroutine F12_Syev

! C = op(A) op(B) (or C = op(A) op(B) + C with Add) via DGEMM
subroutine F12_DGEMM(TA,TB,A,B,C,Add)

  character, intent(in) :: TA, TB
  real(kind=wp), contiguous, intent(in) :: A(:,:), B(:,:)
  real(kind=wp), contiguous, intent(inout) :: C(:,:)
  logical(kind=iwp), intent(in), optional :: Add
  integer(kind=iwp) :: k
  real(kind=wp) :: Beta

  Beta = Zero
  if (present(Add)) then
    if (Add) Beta = One
  end if
  if (TA == 'N') then
    k = size(A,2,kind=iwp)
  else
    k = size(A,1,kind=iwp)
  end if
  if ((size(C,1,kind=iwp) == 0) .or. (size(C,2,kind=iwp) == 0)) return
  call DGEMM_(TA,TB,size(C,1,kind=iwp),size(C,2,kind=iwp),k,One,A,size(A,1,kind=iwp),B,size(B,1,kind=iwp),Beta,C,size(C,1,kind=iwp))

end subroutine F12_DGEMM

! release the CABS (end of an F12 calculation)
subroutine F12_CABS_Free()
  if (allocated(CCABS)) call mma_deallocate(CCABS)
  nCABST = 0
  nCABS(:) = 0
end subroutine F12_CABS_Free

end module F12_CABS
