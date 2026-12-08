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
! The four geminal passes of SF-[2]_R12 / MP2-F12 (f12, f12/r12, f12^2,
! |grad f12|^2) with the half-transformed orbital index restricted to the
! geminal-generating orbitals (no frozen core, no truncated natural
! orbitals). The blocks are returned with the full internal dimension nI,
! zero where a pair index is not a generator:
!   R(p,P,q,Q)   = (p P|f12|q Q)          p, q generators
!   Y(x,r,y,s)   = (x r|f12/r12|y s)      r, s generators, x, y all internal
!   X2(p,t,q,Q)  = (p t|f12^2|q Q)        p, q generators
!   Tau(p,t,q,u) = (p t|grad^2|q u)       p, q generators
! These are all index roles used by the SF-[2]_R12 energy, the exact B, the
! couplings and the MS couplings (checked; the generator masks are applied
! there). Work and memory of the transformations scale with the number of
! generators nG instead of nI; the blocks are formed in the leading part of
! the output arrays and expanded in place.
!
! CI(:,1:nI): internal orbitals of the target basis, CP(:,1:nP) the P space
! (CI first); lGen: generators in the target basis; U (nI x nI): target
! orbitals in terms of the orbitals CIc of the Coulomb pass (CI = CIc U),
! needed for the robust density fit (the Coulomb part is mapped, no pass).

! Gamma: STG exponent; nI, CI, lGen, U, nP, CP: see the header; outputs
! Y, X2, Tau and R (full, R present) or Rp (packed, Rp present)
subroutine F12_Geminal_Blocks(Gamma,nI,CI,lGen,U,nP,CP,Y,X2,Tau,R,Rp)

use F12_Transform, only: F12_Block, F12_Block_Sym, F12_Make_I2, F12_Use_DF
use F12_RPack, only: RP_Alloc, RPk_Type
use F12_DF, only: F12_Bcast, F12_DF_Restrict
use F12_Kernel_Data, only: Free_Geminal, Kernel_GG, Kernel_GG_R, Set_STG, Set_STG_GradSq, Set_STG_Squared
use F12_Union, only: nUT
use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Zero
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: nI, nP
real(kind=wp), intent(in) :: Gamma, CI(nUT,nI), U(nI,nI), CP(nUT,nP)
logical(kind=iwp), intent(in) :: lGen(nI)
real(kind=wp), intent(out) :: Y(nI,nI,nI,nI), X2(nI,nI,nI,nP), Tau(nI,nI,nI,nI)
! R as a full block or pair-symmetric packed (F12_RPack, allocated here)
real(kind=wp), intent(out), optional :: R(nI,nP,nI,nP)
type(RPk_Type), intent(inout), optional :: Rp
integer(kind=iwp) :: g, h, i, nG, x, yy
integer(kind=iwp), allocatable :: idx(:)
real(kind=wp), allocatable :: CG(:,:), W(:,:), Yg(:,:,:,:)

nG = count(lGen,kind=iwp)
call mma_allocate(idx,max(nG,1),label='idx')
nG = 0
do i=1,nI
  if (lGen(i)) then
    nG = nG+1
    idx(nG) = i
  end if
end do
if (present(R)) R(:,:,:,:) = Zero
if (present(Rp)) call RP_Alloc(Rp,nI,nP,'R_PP')
Y(:,:,:,:) = Zero
X2(:,:,:,:) = Zero
Tau(:,:,:,:) = Zero
if (nG == 0) then
  call mma_deallocate(idx)
  return
end if
call mma_allocate(CG,nUT,nG,label='CG')
CG(:,:) = CI(:,idx(1:nG))
if (F12_Use_DF) then
  call mma_allocate(W,nI,nG,label='W')
  W(:,:) = U(:,idx(1:nG))
  ! MPI: the coefficients of the master (as the orbitals in F12_DF)
  call F12_Bcast(W,size(W,kind=iwp))
  call F12_DF_Restrict(W,nG)
  call mma_deallocate(W)
end if

! f12
call Set_STG(Gamma,Kernel_GG)
call F12_Make_I2(.true.,CG,nG)
if (present(R)) then
  call F12_Block(CP,nP,CP,nP,R)
  call Expand13(R,nP,nP)
else
  call F12_Block_Sym(CP,nP,Rp,idx)
end if
! f12/r12: (r x|y s) with the generators r, s half-transformed
call Set_STG(Gamma,Kernel_GG_R)
call F12_Make_I2(.true.,CG,nG,OBSOnly=.true.)
call mma_allocate(Yg,nG,nI,nG,nI,label='Yg')
call F12_Block(CI,nI,CI,nI,Yg)
do yy=1,nI
  do h=1,nG
    do x=1,nI
      do g=1,nG
        Y(x,idx(g),yy,idx(h)) = Yg(g,x,h,yy)
      end do
    end do
  end do
end do
call mma_deallocate(Yg)
! f12^2
call Set_STG_Squared(Gamma)
call F12_Make_I2(.true.,CG,nG)
call F12_Block(CI,nI,CP,nP,X2)
call Expand13(X2,nI,nP)
! |grad_1 f12|^2
call Set_STG_GradSq(Gamma)
call F12_Make_I2(.true.,CG,nG,OBSOnly=.true.)
call F12_Block(CI,nI,CI,nI,Tau)
call Expand13(Tau,nI,nI)
call Free_Geminal()

call mma_deallocate(CG)
call mma_deallocate(idx)

contains

! A holds B(nG,n2,nG,n4) in its leading part: expand in place to
! A(nI,n2,nI,n4), generator g at position idx(g), zero elsewhere
! (target positions never precede their source: backward copy is safe)
subroutine Expand13(A,n2,n4)
  integer(kind=iwp), intent(in) :: n2, n4
  real(kind=wp), intent(inout) :: A(nI*n2*nI*n4)
  integer(kind=iwp) :: g1, g3, i1, i3, j2, j4, ks, kt
  logical(kind=iwp), allocatable :: Keep(:)
  if (nG == nI) return
  do j4=n4,1,-1
    do g3=nG,1,-1
      do j2=n2,1,-1
        do g1=nG,1,-1
          ks = g1+nG*(j2-1+n2*(g3-1+nG*(j4-1)))
          kt = idx(g1)+nI*(j2-1+n2*(idx(g3)-1+nI*(j4-1)))
          A(kt) = A(ks)
        end do
      end do
    end do
  end do
  call mma_allocate(Keep,nI,label='Keep')
  Keep(:) = lGen(:)
  do j4=1,n4
    do i3=1,nI
      do j2=1,n2
        do i1=1,nI
          if (.not. (Keep(i1) .and. Keep(i3))) A(i1+nI*(j2-1+n2*(i3-1+nI*(j4-1)))) = Zero
        end do
      end do
    end do
  end do
  call mma_deallocate(Keep)
end subroutine Expand13

end subroutine F12_Geminal_Blocks
