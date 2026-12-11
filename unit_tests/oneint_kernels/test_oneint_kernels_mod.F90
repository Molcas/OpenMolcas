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

! Unit tests for the one-electron integral kernels MltInt (overlap and
! multipole moments) and KnEInt (kinetic energy).
!
! The kernels are called directly, for primitive cartesian gaussians
! in C1 symmetry, and compared with closed-form reference values. The
! reference expands each cartesian factor around the product center P
! and integrates the resulting powers analytically, i.e. it does not
! use the Gauss-Hermite quadrature of the kernels.

module test_oneint_kernels_mod

use fruit, only: assert_true
use Index_Functions, only: C_Ind, nTri_Elem1
use Integral_Interfaces, only: int_kernel, int_mem
use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Zero, One, Two, Four, Half, Pi
use Definitions, only: wp, iwp, u6

implicit none
private

integer(kind=iwp), parameter :: lMax = 3, lOpMax = 2
real(kind=wp), parameter :: tolerance = 1.0e-12_wp

! A deliberately asymmetric setup: nAlpha /= nBeta, and A, B and the
! operator center C differ in all three coordinates.
real(kind=wp), parameter :: A(3) = [0.1_wp,-0.3_wp,0.7_wp], Alpha(2) = [1.3_wp,0.27_wp], B(3) = [-0.5_wp,0.4_wp,0.2_wp], &
                            Beta(3) = [2.1_wp,0.6_wp,0.15_wp], C(3) = [0.3_wp,0.25_wp,-0.6_wp]

public :: init_kernel_state, test_kinetic, test_kinetic_same_center, test_multipole, test_overlap, test_overlap_same_center

contains

!> Set the module state the kernels depend on: C1 symmetry, no R-matrix
!> or NDDO integrals, and the Gauss-Hermite roots and weights.
subroutine init_kernel_state()
  use Symmetry_Info, only: iChTbl, iOper, nIrrep
  use Sizes_of_Seward, only: S
  use Her_RW, only: nPrp
  use rmat, only: RMat_Type_Integrals
  use NDDO, only: oneel_NDDO
  use dcr_mod, only: DCR_Init

  nIrrep = 1
  iOper(0) = 0
  iChTbl(0,0) = 1
  RMat_Type_Integrals = .false.
  oneel_NDDO = .false.
  nPrp = 4
  S%iAngMx = lMax
  call DCR_Init()
  call SetHer(0)

end subroutine init_kernel_state

subroutine test_overlap()
  call check_mltint(A,B,0)
end subroutine test_overlap

subroutine test_overlap_same_center()
  call check_mltint(A,A,0)
end subroutine test_overlap_same_center

subroutine test_multipole()
  integer(kind=iwp) :: nOrdOp
  do nOrdOp=1,lOpMax
    call check_mltint(A,B,nOrdOp)
  end do
end subroutine test_multipole

subroutine test_kinetic()
  call check_kneint(A,B)
end subroutine test_kinetic

subroutine test_kinetic_same_center()
  call check_kneint(A,A)
end subroutine test_kinetic_same_center

!> Compare MltInt with the reference for all la, lb <= lMax.
subroutine check_mltint(RA,RB,nOrdOp)
  real(kind=wp), intent(in) :: RA(3), RB(3)
  integer(kind=iwp), intent(in) :: nOrdOp
  integer(kind=iwp) :: iA, iB, iComp, ipa, ipb, ixa, ixb, iya, iyb, iza, izb, kx, ky, kz, la, lb, nA, nComp
  real(kind=wp), allocatable :: Ref(:,:,:,:), rFinal(:,:,:,:)
  procedure(int_kernel) :: MltInt
  procedure(int_mem) :: MltMem

  nA = size(Alpha,kind=iwp)
  nComp = nTri_Elem1(nOrdOp)
  do la=0,lMax
    do lb=0,lMax
      call run_kernel(MltInt,MltMem,RA,RB,la,lb,nOrdOp,nComp,rFinal)
      call mma_allocate(Ref,nA*size(Beta,kind=iwp),nTri_Elem1(la),nTri_Elem1(lb),nComp,label='Ref')
      do ixa=la,0,-1
        do iya=la-ixa,0,-1
          iza = la-ixa-iya
          ipa = C_Ind(la,ixa,iza)
          do ixb=lb,0,-1
            do iyb=lb-ixb,0,-1
              izb = lb-ixb-iyb
              ipb = C_Ind(lb,ixb,izb)
              iComp = 0
              do kx=nOrdOp,0,-1
                do ky=nOrdOp-kx,0,-1
                  kz = nOrdOp-kx-ky
                  iComp = iComp+1
                  do iB=1,size(Beta,kind=iwp)
                    do iA=1,nA
                      Ref(iA+(iB-1)*nA,ipa,ipb,iComp) = S1D(ixa,ixb,kx,Alpha(iA),Beta(iB),RA(1),RB(1),C(1))* &
                                                        S1D(iya,iyb,ky,Alpha(iA),Beta(iB),RA(2),RB(2),C(2))* &
                                                        S1D(iza,izb,kz,Alpha(iA),Beta(iB),RA(3),RB(3),C(3))
                    end do
                  end do
                end do
              end do
            end do
          end do
        end do
      end do
      call compare('MltInt',la,lb,nOrdOp,rFinal,Ref)
      call mma_deallocate(rFinal)
      call mma_deallocate(Ref)
    end do
  end do

end subroutine check_mltint

!> Compare KnEInt with the reference -1/2 <a|nabla^2|b> for all la, lb <= lMax.
subroutine check_kneint(RA,RB)
  real(kind=wp), intent(in) :: RA(3), RB(3)
  integer(kind=iwp) :: iA, iB, ipa, ipb, ixa, ixb, iya, iyb, iza, izb, la, lb, nA
  real(kind=wp) :: a_, b_, Sx, Sy, Sz, Tx, Ty, Tz
  real(kind=wp), allocatable :: Ref(:,:,:,:), rFinal(:,:,:,:)
  procedure(int_kernel) :: KnEInt
  procedure(int_mem) :: KnEMem

  nA = size(Alpha,kind=iwp)
  do la=0,lMax
    do lb=0,lMax
      call run_kernel(KnEInt,KnEMem,RA,RB,la,lb,2,1,rFinal)
      call mma_allocate(Ref,nA*size(Beta,kind=iwp),nTri_Elem1(la),nTri_Elem1(lb),1,label='Ref')
      do ixa=la,0,-1
        do iya=la-ixa,0,-1
          iza = la-ixa-iya
          ipa = C_Ind(la,ixa,iza)
          do ixb=lb,0,-1
            do iyb=lb-ixb,0,-1
              izb = lb-ixb-iyb
              ipb = C_Ind(lb,ixb,izb)
              do iB=1,size(Beta,kind=iwp)
                do iA=1,nA
                  a_ = Alpha(iA)
                  b_ = Beta(iB)
                  Sx = S1D(ixa,ixb,0,a_,b_,RA(1),RB(1),C(1))
                  Sy = S1D(iya,iyb,0,a_,b_,RA(2),RB(2),C(2))
                  Sz = S1D(iza,izb,0,a_,b_,RA(3),RB(3),C(3))
                  Tx = T1D(ixa,ixb,a_,b_,RA(1),RB(1))
                  Ty = T1D(iya,iyb,a_,b_,RA(2),RB(2))
                  Tz = T1D(iza,izb,a_,b_,RA(3),RB(3))
                  Ref(iA+(iB-1)*nA,ipa,ipb,1) = Tx*Sy*Sz+Sx*Ty*Sz+Sx*Sy*Tz
                end do
              end do
            end do
          end do
        end do
      end do
      call compare('KnEInt',la,lb,2,rFinal,Ref)
      call mma_deallocate(rFinal)
      call mma_deallocate(Ref)
    end do
  end do

end subroutine check_kneint

!> Call a kernel the way OneEl_IJ does, for one pair of primitive shells.
subroutine run_kernel(Kernel,KrnlMm,RA,RB,la,lb,nOrdOp,nComp,rFinal)
  procedure(int_kernel) :: Kernel
  procedure(int_mem) :: KrnlMm
  real(kind=wp), intent(in) :: RA(3), RB(3)
  integer(kind=iwp), intent(in) :: la, lb, nOrdOp, nComp
  real(kind=wp), allocatable, intent(out) :: rFinal(:,:,:,:)
  integer(kind=iwp) :: iChO(nComp), iStabM(0:0), lOper(nComp), Mem, nAlpha, nBeta, nHer, nZeta
  real(kind=wp) :: CoorO(3,nComp), PtChrg(1)
  real(kind=wp), allocatable :: Array(:), P(:,:), rKappa(:), Zeta(:), ZInv(:)

  nAlpha = size(Alpha,kind=iwp)
  nBeta = size(Beta,kind=iwp)
  nZeta = nAlpha*nBeta
  call KrnlMm(nHer,Mem,la,lb,nOrdOp)
  call mma_allocate(Zeta,nZeta,label='Zeta')
  call mma_allocate(ZInv,nZeta,label='ZInv')
  call mma_allocate(rKappa,nZeta,label='rKappa')
  call mma_allocate(P,nZeta,3,label='P')
  call mma_allocate(Array,nZeta*Mem,label='Array')
  call mma_allocate(rFinal,nZeta,nTri_Elem1(la),nTri_Elem1(lb),nComp,label='rFinal')
  call ZXia(Zeta,ZInv,nAlpha,nBeta,Alpha,Beta)
  call Setup1(Alpha,nAlpha,Beta,nBeta,RA,RB,rKappa,P,ZInv)

  lOper(:) = 1
  iChO(:) = 0
  iStabM(0) = 0
  CoorO(1,:) = C(1)
  CoorO(2,:) = C(2)
  CoorO(3,:) = C(3)
  PtChrg(1) = Zero
  Array(:) = Zero

  call Kernel(Alpha,nAlpha,Beta,nBeta,Zeta,ZInv,rKappa,P,rFinal,nZeta,nComp,nComp,la,lb,RA,RB,nHer,Array,Mem,CoorO,nOrdOp, &
              lOper,iChO,iStabM,1,PtChrg,1,0)

  call mma_deallocate(Zeta)
  call mma_deallocate(ZInv)
  call mma_deallocate(rKappa)
  call mma_deallocate(P)
  call mma_deallocate(Array)

end subroutine run_kernel

subroutine compare(Kernel,la,lb,nOrdOp,rFinal,Ref)
  character(len=*), intent(in) :: Kernel
  integer(kind=iwp), intent(in) :: la, lb, nOrdOp
  real(kind=wp), intent(in) :: rFinal(:,:,:,:), Ref(:,:,:,:)
  real(kind=wp) :: Err, Scl
  logical(kind=iwp) :: ok

  Scl = max(One,maxval(abs(Ref)))
  Err = maxval(abs(rFinal-Ref))
  ! a zero reference would make the test meaningless
  ok = (maxval(abs(Ref)) > Zero) .and. (Err <= tolerance*Scl)
  if (.not. ok) write(u6,'(A,3(A,I2),2(A,ES10.3))') Kernel,': la=',la,' lb=',lb,' nOrdOp=',nOrdOp,' max error=',Err,' scale=',Scl
  call assert_true(ok)

end subroutine compare

!> int (x-A)^i (x-B)^j (x-C)^k exp(-a(x-A)^2-b(x-B)^2) dx, exactly.
function S1D(i,j,k,a,b,RA,RB,RC)
  real(kind=wp) :: S1D
  integer(kind=iwp), intent(in) :: i, j, k
  real(kind=wp), intent(in) :: a, b, RA, RB, RC
  integer(kind=iwp) :: s, t, u
  real(kind=wp) :: p, PA, PB, PC, RP

  p = a+b
  RP = (a*RA+b*RB)/p
  PA = RP-RA
  PB = RP-RB
  PC = RP-RC
  S1D = Zero
  do s=0,i
    do t=0,j
      do u=0,k
        S1D = S1D+Binom(i,s)*Binom(j,t)*Binom(k,u)*Pow(PA,i-s)*Pow(PB,j-t)*Pow(PC,k-u)*GMom(s+t+u,p)
      end do
    end do
  end do
  S1D = exp(-a*b/p*(RA-RB)**2)*S1D

end function S1D

!> -1/2 int (x-A)^i e^{-a(x-A)^2} d^2/dx^2 (x-B)^j e^{-b(x-B)^2} dx
function T1D(i,j,a,b,RA,RB)
  real(kind=wp) :: T1D
  integer(kind=iwp), intent(in) :: i, j
  real(kind=wp), intent(in) :: a, b, RA, RB

  T1D = -Two*b*real(2*j+1,kind=wp)*S1D(i,j,0,a,b,RA,RB,Zero)+Four*b**2*S1D(i,j+2,0,a,b,RA,RB,Zero)
  if (j >= 2) T1D = T1D+real(j*(j-1),kind=wp)*S1D(i,j-2,0,a,b,RA,RB,Zero)
  T1D = -Half*T1D

end function T1D

!> int t^n exp(-p t^2) dt
function GMom(n,p)
  real(kind=wp) :: GMom
  integer(kind=iwp), intent(in) :: n
  real(kind=wp), intent(in) :: p
  integer(kind=iwp) :: m

  if (mod(n,2) == 1) then
    GMom = Zero
  else
    GMom = sqrt(Pi/p)
    do m=1,n-1,2
      GMom = GMom*real(m,kind=wp)/(Two*p)
    end do
  end if

end function GMom

function Binom(n,k)
  real(kind=wp) :: Binom
  integer(kind=iwp), intent(in) :: n, k
  integer(kind=iwp) :: m

  Binom = One
  do m=1,k
    Binom = Binom*real(n-k+m,kind=wp)/real(m,kind=wp)
  end do

end function Binom

!> x^n, with x^0 = 1 also for x = 0 (0.0**0 is not allowed in Fortran)
function Pow(x,n)
  real(kind=wp) :: Pow
  real(kind=wp), intent(in) :: x
  integer(kind=iwp), intent(in) :: n

  if (n == 0) then
    Pow = One
  else
    Pow = x**n
  end if

end function Pow

end module test_oneint_kernels_mod
