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
! Integral transformation to (i p|K|j q), i, j occupied, for the union
! basis (prototype, in core):
!
!   1. F12_Make_I2(UseF12,CO): run all shell quartets (WithABS) and
!      accumulate the first quarter-transformed integrals
!        I1(i,b,c,d) = sum_a CO(a,i) (ab|cd)
!      over all distinct permutations of every unique integral (a
!      bitmap over canonical quartets skips duplicates delivered by
!      Eval_IJKL); then I2(i,b,j,d) = sum_c CO(c,j) I1(i,b,c,d).
!   2. F12_Block(C1,C2,B): B(i,p,j,q) = sum_bd C1(b,p) C2(d,q) I2(i,b,j,d)
!      for any coefficient sets (OBS MOs, CABS, ...).
!
! Memory: nO*nUT**3 (I1) + nUT**4/64 bits; for test-sized molecules.

module F12_Transform

use, intrinsic :: iso_fortran_env, only: int64
use Index_Functions, only: iTri, nTri_Elem
use F12_Union, only: F12_Union_Aux, nUT, WithAux
use F12_DF, only: F12_Bcast, F12_DF_Block, F12_DF_Block_Sym, F12_DF_Prepare, F12_GSum
use F12_CABS, only: F12_DGEMM
use BLAS_wrappers, only: dgemm_
use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Zero, One, Half
use Definitions, only: wp, iwp

implicit none
private

! nO occupied orbitals CO(nUT,nO) of the last F12_Make_I2; I1(i,b,c,d),
! I2(i,b,j,d) (see the header); Done: bitmap of the canonical quartets
integer(kind=iwp) :: nO = 0
integer(kind=int64), allocatable :: Done(:)
real(kind=wp), allocatable :: CO(:,:), I1(:,:,:,:), I2(:,:,:,:)
! density fitting with the RI auxiliary basis (F12_DF): F12_Make_I2 and
! F12_Block then use three-center integrals (robust fit for F12 kernels)
logical(kind=iwp) :: F12_Use_DF = .false.

! Act_Q1 and F12_Store_Q1 are public only because they are passed as actual
! arguments (older gfortran flags them as unused otherwise)
public :: Act_Q1, F12_Block, F12_Block_Sym, F12_Make_I2, F12_Store_Q1, F12_Transform_Free, F12_Use_DF, I2

contains

! step 1 of the header for the current kernel (UseF12) or the Coulomb
! operator, occupied orbitals COcc(nUT,nOcc); exact (I2) or via F12_DF
subroutine F12_Make_I2(UseF12,COcc,nOcc,FJ,FK,DOcc,OBSOnly)

  logical(kind=iwp), intent(in) :: UseF12
  integer(kind=iwp), intent(in) :: nOcc
  real(kind=wp), intent(in) :: COcc(nUT,nOcc)
  ! optional (Coulomb pass): FJ(c,d) = sum_i (ii|cd), FK(b,d) = sum_i (bi|id) in the union AO basis
  real(kind=wp), intent(out), optional :: FJ(nUT,nUT), FK(nUT,nUT)
  ! optional density over the occupied (internal) orbitals: then
  ! FJ = 1/2 sum_tu D_tu (tu|cd), FK = 1/2 sum_tu D_tu (ct|ud)
  ! (D = 2 delta for a closed shell gives the definitions above)
  real(kind=wp), intent(in), optional :: DOcc(nOcc,nOcc)
  ! OBSOnly: only blocks between orbitals expanded in the OBS will be
  ! requested (e.g. (ij|K|kl)): the ABS shells are skipped
  logical(kind=iwp), intent(in), optional :: OBSOnly
  integer(kind=int64) :: nK, nP
  integer(kind=iwp) :: d, i, u
  real(kind=wp) :: wtu
  logical(kind=iwp) :: OBS_

  OBS_ = .false.
  if (present(OBSOnly)) OBS_ = OBSOnly
  call F12_Transform_Free()
  nO = nOcc
  if (F12_Use_DF) then
    if (.not. WithAux) call F12_Union_Aux()
    call F12_DF_Prepare(UseF12,COcc,nOcc,FJ,FK,DOcc,OBS_)
    return
  end if
  call mma_allocate(CO,nUT,nO,label='CO')
  CO(:,:) = COcc(:,:)
  ! MPI: the orbitals of the master on all processes (see F12_DF)
  call F12_Bcast(CO,size(CO,kind=iwp))
  ! int64 on purpose: nTri_Elem is iwp and overflows here in 32-bit-integer builds
  nP = int(nUT,kind=int64)*(nUT+1)/2
  nK = nTri_Elem(nP)
  call mma_allocate(Done,int(nK/64+1,iwp),label='Done')
  Done(:) = 0
  call mma_allocate(I1,nO,nUT,nUT,nUT,label='I1')
  I1(:,:,:,:) = Zero

  if (OBS_) then
    call F12_Eval_All(UseF12,'Valence',F12_Store_Q1,.true.)
  else
    call F12_Eval_All(UseF12,'WithABS',F12_Store_Q1,.true.)
  end if
  call mma_deallocate(Done)
  ! MPI: each process has the contributions of its shell quartets
  call F12_GSum(I1,size(I1,kind=iwp))

  ! I2(i,b,j,d) = sum_c I1(i,b,c,d) CO(c,j)
  call mma_allocate(I2,nO,nUT,nO,nUT,label='I2')
  if (present(FJ)) then
    FJ(:,:) = Zero
    do d=1,nUT
      do i=1,nO
        if (present(DOcc)) then
          do u=1,nO
            wtu = Half*DOcc(i,u)
            if (wtu /= Zero) FJ(:,d) = FJ(:,d)+wtu*matvec_tu(i,u,d)
          end do
        else
          FJ(:,d) = FJ(:,d)+matvec_tu(i,i,d)
        end if
      end do
    end do
  end if
  ! per d: the slab I1(:,:,:,d) is an (nO nUT) x nUT matrix, I2(:,:,:,d) an (nO nUT) x nO one
  do d=1,nUT
    call dgemm_('N','N',nO*nUT,nO,nUT,One,I1(1,1,1,d),nO*nUT,CO,nUT,Zero,I2(1,1,1,d),nO*nUT)
  end do
  call mma_deallocate(I1)
  if (present(FK)) then
    FK(:,:) = Zero
    do i=1,nO
      if (present(DOcc)) then
        do u=1,nO
          wtu = Half*DOcc(i,u)
          if (wtu /= Zero) FK(:,:) = FK(:,:)+wtu*I2(i,:,u,:)
        end do
      else
        FK(:,:) = FK(:,:)+I2(i,:,i,:)
      end if
    end do
  end if

  contains

  ! sum_b CO(b,u) I1(t,b,c,d) for all c (= (tu|cd))
  function matvec_tu(tt,uu,dd) result(R)
    real(kind=wp) :: R(nUT)
    integer(kind=iwp), intent(in) :: tt, uu, dd
    integer(kind=iwp) :: bb
    R(:) = Zero
    do bb=1,nUT
      R(:) = R(:)+CO(bb,uu)*I1(tt,bb,:,dd)
    end do
  end function matvec_tu

end subroutine F12_Make_I2

! B(i,p,j,q) = sum_bd C1(b,p) C2(d,q) I2(i,b,j,d)
subroutine F12_Block(C1,n1,C2,n2,B)

  integer(kind=iwp), intent(in) :: n1, n2
  real(kind=wp), intent(in) :: C1(nUT,n1), C2(nUT,n2)
  real(kind=wp), intent(out) :: B(nO,n1,nO,n2)
  integer(kind=iwp) :: i, j
  real(kind=wp), allocatable :: Xb(:,:), Yb(:,:), Zb(:,:)

  if (F12_Use_DF) then
    call F12_DF_Block(C1,n1,C2,n2,B)
    return
  end if

  call mma_allocate(Xb,nUT,nUT,label='Xb')
  call mma_allocate(Yb,n1,nUT,label='Yb')
  call mma_allocate(Zb,n1,n2,label='Zb')
  do j=1,nO
    do i=1,nO
      Xb(:,:) = I2(i,:,j,:)
      call F12_DGEMM('T','N',C1,Xb,Yb)
      call F12_DGEMM('N','N',Yb,C2,Zb)
      B(i,:,j,:) = Zb(:,:)
    end do
  end do
  call mma_deallocate(Xb)
  call mma_deallocate(Yb)
  call mma_deallocate(Zb)

end subroutine F12_Block

! pair-symmetric block B(i,P,j,Q) = sum_bd C(b,P) C(d,Q) I2(i,b,j,d) straight
! into the packed storage Rp (F12_RPack, nI layout): transformation orbital
! i at the internal position idx(i), only P >= Q kept
subroutine F12_Block_Sym(C,n,Rp,idx)

  use F12_RPack, only: RP_Nr, RP_Off, RPk_Type

  integer(kind=iwp), intent(in) :: n, idx(nO)
  real(kind=wp), intent(in) :: C(nUT,n)
  type(RPk_Type), intent(inout) :: Rp
  integer(kind=iwp) :: i, j, k0, nI, nr, P, Q
  real(kind=wp), allocatable :: Xb(:,:), Yb(:,:), Zb(:,:)

  if (F12_Use_DF) then
    call F12_DF_Block_Sym(C,n,Rp,idx)
    return
  end if

  nI = Rp%nI
  call mma_allocate(Xb,nUT,nUT,label='Xb')
  call mma_allocate(Yb,n,nUT,label='Yb')
  call mma_allocate(Zb,n,n,label='Zb')
  do j=1,nO
    do i=1,nO
      Xb(:,:) = I2(i,:,j,:)
      call F12_DGEMM('T','N',C,Xb,Yb)
      call F12_DGEMM('N','N',Yb,C,Zb)
      do Q=1,n
        nr = RP_Nr(Rp,Q)
        k0 = RP_Off(Rp,Q)
        do P=Q,n
          Rp%Pk(k0+idx(i)+nI*(P-Q)+nr*(idx(j)-1)) = Zb(P,Q)
        end do
      end do
    end do
  end do
  call mma_deallocate(Xb)
  call mma_deallocate(Yb)
  call mma_deallocate(Zb)

end subroutine F12_Block_Sym

! release I1, I2 and the orbitals of the last transformation
subroutine F12_Transform_Free()
  if (allocated(CO)) call mma_deallocate(CO)
  if (allocated(I1)) call mma_deallocate(I1)
  if (allocated(I2)) call mma_deallocate(I2)
  if (allocated(Done)) call mma_deallocate(Done)
  nO = 0
end subroutine F12_Transform_Free

! Act routine for F12_SO_Blocks: first quarter transformation
subroutine Act_Q1(XInt,nRow,nCol,iCol,i0,j0,k0,l0,iBas,jBas,kBas,lBas)

  integer(kind=iwp), intent(in) :: nRow, nCol, iCol, i0, j0, k0, l0, iBas, jBas, kBas, lBas
  real(kind=wp), intent(in) :: XInt(nRow,nCol)
  integer(kind=int64) :: iK, iP, iR, iW
  integer(kind=iwp) :: i, iBit, j, k, l, m, mm, n, q(4), t(4,8)
  real(kind=wp) :: A
  logical(kind=iwp) :: Dup
  ! Perm(:,m): positions in (i,j,k,l) = q(1:4) of the m-th permutation (ij|kl), (ji|kl), ..., (lk|ji)
  integer(kind=iwp), parameter :: Perm(4,8) = reshape([1,2,3,4,2,1,3,4,1,2,4,3,2,1,4,3,3,4,1,2,4,3,1,2,3,4,2,1,4,3,2,1],[4,8])

  n = 0
  do l=l0,l0+lBas-1
    do k=k0,k0+kBas-1
      do j=j0,j0+jBas-1
        do i=i0,i0+iBas-1
          n = n+1
          A = XInt(n,iCol)
          ! canonical quartet index
          iP = int(max(i,j),kind=int64)*(max(i,j)-1)/2+min(i,j)
          iR = int(max(k,l),kind=int64)*(max(k,l)-1)/2+min(k,l)
          ! int64 on purpose: nTri_Elem is iwp and overflows here in 32-bit-integer builds
          iK = iTri(iP,iR)-1
          iW = iK/64+1
          iBit = int(mod(iK,64),iwp)
          if (btest(Done(iW),iBit)) cycle
          Done(iW) = ibset(Done(iW),iBit)
          if (A == Zero) cycle
          ! the 8 index permutations of (ij|kl)
          q(1) = i
          q(2) = j
          q(3) = k
          q(4) = l
          do m=1,8
            t(:,m) = q(Perm(:,m))
          end do
          do m=1,8
            Dup = .false.
            do mm=1,m-1
              if (all(t(:,mm) == t(:,m))) Dup = .true.
            end do
            if (Dup) cycle
            I1(:,t(2,m),t(3,m),t(4,m)) = I1(:,t(2,m),t(3,m),t(4,m))+A*CO(t(1,m),:)
          end do
        end do
      end do
    end do
  end do

end subroutine Act_Q1

! Int_PostProcess target of the F12 integral passes (interface int_wrout):
! the SO/AO integral block of one shell quartet to Act_Q1 via F12_SO_Blocks
subroutine F12_Store_Q1( &
#                       define _CALLING_
#                       include "int_wrout_interface.fh"
                       )

  use F12_SO_Blocks_Mod, only: F12_SO_Blocks

# include "int_wrout_interface.fh"

# include "macros.fh"
  unused_var(iSOSym)
  unused_var(TInt)

  call F12_SO_Blocks(ijkl,AOInt,SOInt,nSOint,mSym,nSD,iSD4,Act_Q1)

end subroutine F12_Store_Q1

end module F12_Transform
