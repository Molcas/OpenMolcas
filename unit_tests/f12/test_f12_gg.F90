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
! Unit tests for the F12 kernels in Rys_F12, primitive (a s|K|c s)
! integrals, la, lc <= lMax, all Cartesian components.
!
! References, independent of the Rys/2D-recurrence code:
!
! * Gaussian geminal exp(-w r12**2) (optionally times (x1-x2)**k): the
!   integral factorizes into x, y and z factors, each a 2D Gaussian
!   integral evaluated by Cholesky-transformed Gauss-Hermite quadrature
!   (exact for the polynomial degrees involved).
! * r12**2 exp(-w r12**2): sum over directions of the k = 2 factor.
! * exp(-w r12**2)/r12: 1/r = 2/sqrt(pi) int_0^inf exp(-u**2 r**2) du,
!   with u = sqrt(sigma) t/sqrt(1-t**2), integrated over t in [0,1] by
!   Gauss-Legendre quadrature of the Gaussian-geminal reference.
!
! In addition: f12/r12 at w = 0 against the regular Coulomb Rys/TERI
! path of Seward, and r12**2 kernel against -d/dw of the GG kernel.

module test_f12_gg_mod

use fruit, only: assert_equals, assert_true
use F12_Kernel_Data, only: Kernel_GG, Kernel_GG_R, Kernel_R2_GG, Mem_Rys_F12, Set_Geminal, Set_Geminal_DComm, Set_Geminal_Squared
use Index_Functions, only: C3_Ind3, nTri3_Elem1
use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Zero, One, Two, Four, Six, Half, Quart, OneHalf
use Definitions, only: wp, iwp, u6

implicit none
private

integer(kind=iwp), parameter :: lMax = 3, nGH = 16, nGL = 64
integer(kind=iwp), parameter :: Ref_GG = 1, Ref_GGR = 2, Ref_R2GG = 3
real(kind=wp), parameter :: RelTol = 1.0e-11_wp
real(kind=wp) :: wGH(nGH), wGL(nGL), xGH(nGH), xGL(nGL)
logical(kind=iwp) :: Verbose = .true.

! primitive exponents and centres: a at A, b (s) at B, c at C, d (s) at D
real(kind=wp), parameter :: Al = 1.3_wp, Be = 0.45_wp, De = 2.1_wp, Ga = 0.9_wp
real(kind=wp), parameter :: CA(3) = [0.10_wp,-0.20_wp,0.30_wp], CB(3) = [0.70_wp,0.40_wp,-0.50_wp], &
                            CC(3) = [-0.60_wp,0.80_wp,0.20_wp], CD(3) = [0.30_wp,-0.90_wp,1.10_wp]

public :: init_quadratures, test_gg_contracted, test_gg_overlap_limit, test_gg_sensitivity, test_gg_single, test_gg_squared, &
          test_ggr_contracted, test_ggr_coulomb_limit, test_ggr_single, test_quad_sanity, test_r2gg_dcomm, test_r2gg_fd, &
          test_r2gg_single

contains

!======================================================================*
! Quadratures

subroutine init_quadratures()
  integer(kind=iwp) :: i, it, j, m
  real(kind=wp) :: p1, p2, p3, pim4, pp, z, z1
  ! Gauss-Hermite: int exp(-y**2) f(y) dy
  pim4 = One/sqrt(sqrt(Four*atan(One)))
  m = nGH/2 ! nGH even
  z = Zero
  pp = One
  do i=1,m
    if (i == 1) then
      z = sqrt(real(2*nGH+1,wp))-1.85575_wp*real(2*nGH+1,wp)**(-0.16667_wp)
    else if (i == 2) then
      z = z-1.14_wp*real(nGH,wp)**0.426_wp/z
    else if (i == 3) then
      z = 1.86_wp*z-0.86_wp*xGH(1)
    else if (i == 4) then
      z = 1.91_wp*z-0.91_wp*xGH(2)
    else
      z = Two*z-xGH(i-2)
    end if
    do it=1,200
      p1 = pim4
      p2 = Zero
      do j=1,nGH
        p3 = p2
        p2 = p1
        p1 = z*sqrt(Two/j)*p2-sqrt(real(j-1,wp)/j)*p3
      end do
      pp = sqrt(Two*nGH)*p2
      z1 = z
      z = z1-p1/pp
      if (abs(z-z1) <= 1.0e-15_wp) exit
    end do
    xGH(i) = z
    xGH(nGH+1-i) = -z
    wGH(i) = Two/(pp*pp)
    wGH(nGH+1-i) = wGH(i)
  end do
  ! Gauss-Legendre on [0,1]
  m = nGL/2 ! nGL even
  do i=1,m
    z = cos(Four*atan(One)*(i-Quart)/(nGL+Half))
    do it=1,200
      p1 = One
      p2 = Zero
      do j=1,nGL
        p3 = p2
        p2 = p1
        p1 = ((2*j-1)*z*p2-(j-1)*p3)/j
      end do
      pp = nGL*(z*p1-p2)/(z*z-One)
      z1 = z
      z = z1-p1/pp
      if (abs(z-z1) <= 1.0e-15_wp) exit
    end do
    xGL(i) = Half*(One-z)
    xGL(nGL+1-i) = Half*(One+z)
    wGL(i) = One/((One-z*z)*pp*pp)
    wGL(nGL+1-i) = wGL(i)
  end do
end subroutine init_quadratures

!======================================================================*
! References

! One Cartesian factor of the GG reference integral, with an extra
! factor (x1-x2)**ik
function Ref1D(ia,ic,ik,w,A,B,C,D) result(Res)
  real(kind=wp) :: Res
  integer(kind=iwp), intent(in) :: ia, ic, ik
  real(kind=wp), intent(in) :: w, A, B, C, D
  integer(kind=iwp) :: i, j
  real(kind=wp) :: b1, b2, c0, Det, L11, L21, L22, M11, M12, M22, mu1, mu2, S, x1, x2
  M11 = Al+Be+w
  M22 = Ga+De+w
  M12 = -w
  b1 = Al*A+Be*B
  b2 = Ga*C+De*D
  c0 = Al*A**2+Be*B**2+Ga*C**2+De*D**2
  Det = (Al+Be)*(Ga+De)+w*(Al+Be+Ga+De)   ! = M11*M22-M12**2, cancellation free
  mu1 = (M22*b1-M12*b2)/Det
  mu2 = (M11*b2-M12*b1)/Det
  L11 = sqrt(M11)
  L21 = M12/L11
  L22 = sqrt(Det/M11)                     ! = sqrt(M22-L21**2)
  S = Zero
  do i=1,nGH
    do j=1,nGH
      x1 = mu1+xGH(i)/L11-L21*xGH(j)/(L11*L22)
      x2 = mu2+xGH(j)/L22
      S = S+wGH(i)*wGH(j)*(x1-A)**ia*(x2-C)**ic*(x1-x2)**ik
    end do
  end do
  Res = exp(-c0+b1*mu1+b2*mu2)*S/(L11*L22)
end function Ref1D

! (na s| exp(-w r12**2) |nc s)                  for iKer = Ref_GG
! (na s| r12**2 exp(-w r12**2) |nc s)           for iKer = Ref_R2GG
function RefGG1(na,nc,w,iKer) result(Res)
  real(kind=wp) :: Res
  integer(kind=iwp), intent(in) :: na(3), nc(3), iKer
  real(kind=wp), intent(in) :: w
  integer(kind=iwp) :: iCar, iDir
  real(kind=wp) :: Tmp
  if (iKer == Ref_GG) then
    Res = One
    do iCar=1,3
      Res = Res*Ref1D(na(iCar),nc(iCar),0,w,CA(iCar),CB(iCar),CC(iCar),CD(iCar))
    end do
  else
    Res = Zero
    do iDir=1,3
      Tmp = One
      do iCar=1,3
        if (iCar == iDir) then
          Tmp = Tmp*Ref1D(na(iCar),nc(iCar),2,w,CA(iCar),CB(iCar),CC(iCar),CD(iCar))
        else
          Tmp = Tmp*Ref1D(na(iCar),nc(iCar),0,w,CA(iCar),CB(iCar),CC(iCar),CD(iCar))
        end if
      end do
      Res = Res+Tmp
    end do
  end if
end function RefGG1

! (na s| exp(-w r12**2)/r12 |nc s)
function RefGGR1(na,nc,w) result(Res)
  real(kind=wp) :: Res
  integer(kind=iwp), intent(in) :: na(3), nc(3)
  real(kind=wp), intent(in) :: w
  integer(kind=iwp) :: i
  real(kind=wp) :: dudt, Rho, Sigma, t, u
  Rho = (Al+Be)*(Ga+De)/(Al+Be+Ga+De)
  Sigma = Rho+w
  Res = Zero
  do i=1,nGL
    t = xGL(i)
    u = sqrt(Sigma)*t/sqrt(One-t*t)
    dudt = sqrt(Sigma)/(One-t*t)**OneHalf
    Res = Res+wGL(i)*dudt*RefGG1(na,nc,w+u*u,Ref_GG)
  end do
  Res = Res*Two/sqrt(Four*atan(One))
end function RefGGR1

function RefKernel(na,nc,nG,W,Cf,iKer) result(Res)
  real(kind=wp) :: Res
  integer(kind=iwp), intent(in) :: na(3), nc(3), nG, iKer
  real(kind=wp), intent(in) :: W(nG), Cf(nG)
  integer(kind=iwp) :: iG
  Res = Zero
  do iG=1,nG
    if (iKer == Ref_GGR) then
      Res = Res+Cf(iG)*RefGGR1(na,nc,W(iG))
    else
      Res = Res+Cf(iG)*RefGG1(na,nc,W(iG),iKer)
    end if
  end do
end function RefKernel

!======================================================================*
! Integrals from the code under test

! All Cartesian (la s|K|lc s) with Rys_F12 (UseF12) or with the regular
! Coulomb Rys/TERI path of Seward. Out(ie,if) with the C3_Ind ordering.
subroutine Compute_Shells(la,lc,UseF12,Out)
  use Breit, only: nOrdOp
  use Rys_interfaces, only: cff2d_kernel, modu2_kernel, rys2d_kernel, rys_driver, tval_kernel
  integer(kind=iwp), intent(in) :: la, lc
  logical(kind=iwp), intent(in) :: UseF12
  real(kind=wp), intent(out) :: Out(nTri3_Elem1(la)-nTri3_Elem1(la-1),nTri3_Elem1(lc)-nTri3_Elem1(lc-1))
  integer(kind=iwp) :: iAnga(4), Ind_ab(2), Ind_cd(2), mabMax, mabMin, mcdMax, mcdMin, nab, nArray, ncd
  real(kind=wp) :: Alpha_(1), Beta_(1), CoorAC(3,2), Coori(3,4), Delta_(1), EInv(1), Eta(1), Gamma_(1), P(1,3), Q(1,3), rKab(1), &
                   rKcd(1), Zeta(1), ZInv(1)
  real(kind=wp), allocatable :: Array(:)
  procedure(cff2d_kernel) :: vCff2D
  procedure(modu2_kernel) :: ModU2
  procedure(rys2d_kernel) :: vRys2D
  procedure(rys_driver) :: Rys_F12
  procedure(tval_kernel) :: TERI

  nOrdOp = 0
  call DoZeta([Al],1,[Be],1,CA,CB,P,Zeta,rKab,ZInv,Alpha_,Beta_,Ind_ab)
  call DoZeta([Ga],1,[De],1,CC,CD,Q,Eta,rKcd,EInv,Gamma_,Delta_,Ind_cd)
  Coori(:,1) = CA(:)
  Coori(:,2) = CB(:)
  Coori(:,3) = CC(:)
  Coori(:,4) = CD(:)
  CoorAC(:,1) = CA(:)
  CoorAC(:,2) = CC(:)
  iAnga(:) = [la,0,lc,0]
  mabMin = nTri3_Elem1(la-1)
  mabMax = nTri3_Elem1(la)-1
  mcdMin = nTri3_Elem1(lc-1)
  mcdMax = nTri3_Elem1(lc)-1
  nab = mabMax-mabMin+1
  ncd = mcdMax-mcdMin+1
  if (UseF12) then
    nArray = Mem_Rys_F12(iAnga,1)
  else
    nArray = 100000
  end if
  call mma_allocate(Array,nArray,label='Array')
  Array(:) = Zero
  if (UseF12) then
    call Rys_F12(iAnga,1,Zeta,ZInv,1,Eta,EInv,1,P,1,Q,1,rKab,rKcd,Coori,Coori,CoorAC,mabMin,mabMax,mcdMin,mcdMax,Array, &
                 nArray,TERI,ModU2,vCff2D,vRys2D,.false.)
  else
    call Rys(iAnga,1,Zeta,ZInv,1,Eta,EInv,1,P,1,Q,1,rKab,rKcd,Coori,Coori,CoorAC,mabMin,mabMax,mcdMin,mcdMax,Array,nArray, &
             TERI,ModU2,vCff2D,vRys2D,.false.)
  end if
  Out(:,:) = reshape(Array(1:nab*ncd),[nab,ncd])
  call mma_deallocate(Array)
end subroutine Compute_Shells

! Max relative error of Rys_F12 (current kernel) vs. the reference
function Check_Shells(la,lc,nG,W,Cf,iKer) result(ErrMax)
  real(kind=wp) :: ErrMax
  integer(kind=iwp), intent(in) :: la, lc, nG, iKer
  real(kind=wp), intent(in) :: W(nG), Cf(nG)
  integer(kind=iwp) :: ie, if_, ixa, ixc, iya, iyc, iza, izc
  real(kind=wp) :: Err, Ref, Val
  real(kind=wp), allocatable :: Out(:,:)

  call mma_allocate(Out,nTri3_Elem1(la)-nTri3_Elem1(la-1),nTri3_Elem1(lc)-nTri3_Elem1(lc-1),label='Out')
  call Compute_Shells(la,lc,.true.,Out)
  ErrMax = Zero
  do ixa=la,0,-1
    do iya=la-ixa,0,-1
      iza = la-ixa-iya
      ie = C3_Ind3(ixa,iya,iza)-nTri3_Elem1(la-1)
      do ixc=lc,0,-1
        do iyc=lc-ixc,0,-1
          izc = lc-ixc-iyc
          if_ = C3_Ind3(ixc,iyc,izc)-nTri3_Elem1(lc-1)
          Val = Out(ie,if_)
          Ref = RefKernel([ixa,iya,iza],[ixc,iyc,izc],nG,W,Cf,iKer)
          Err = abs(Val-Ref)/max(abs(Ref),1.0e-3_wp)
          if (Verbose .and. (Err > RelTol)) write(u6,'(a,6i2,3es22.13)') ' mismatch:',ixa,iya,iza,ixc,iyc,izc,Val,Ref,Err
          ErrMax = max(ErrMax,Err)
        end do
      end do
    end do
  end do
  call mma_deallocate(Out)
end function Check_Shells

subroutine Check_All(nG,W,Cf,iKer)
  integer(kind=iwp), intent(in) :: nG, iKer
  real(kind=wp), intent(in) :: W(nG), Cf(nG)
  integer(kind=iwp) :: la, lc
  real(kind=wp) :: Err
  character(len=40) :: Msg
  do la=0,lMax
    do lc=0,lMax
      Err = Check_Shells(la,lc,nG,W,Cf,iKer)
      write(Msg,'(a,i1,a,i1,a,es9.2)') 'la=',la,' lc=',lc,' relerr=',Err
      call assert_true(Err <= RelTol,trim(Msg))
    end do
  end do
end subroutine Check_All

!======================================================================*
! Tests

subroutine test_quad_sanity()
  real(kind=wp) :: SqPi
  SqPi = sqrt(Four*atan(One))
  call assert_equals(sum(wGH),SqPi,1.0e-13_wp)
  call assert_equals(sum(wGH*xGH**2),Half*SqPi,1.0e-13_wp)
  call assert_equals(sum(wGL),One,1.0e-14_wp)
  call assert_equals(sum(wGL*xGL**5),One/Six,1.0e-14_wp)
end subroutine test_quad_sanity

subroutine test_gg_overlap_limit()
  ! w = 0: the integral is a product of two overlap distributions
  call Set_Geminal(1,[Zero],[One],Kernel_GG)
  call Check_All(1,[Zero],[One],Ref_GG)
end subroutine test_gg_overlap_limit

subroutine test_gg_single()
  call Set_Geminal(1,[0.8_wp],[One],Kernel_GG)
  call Check_All(1,[0.8_wp],[One],Ref_GG)
end subroutine test_gg_single

subroutine test_gg_contracted()
  real(kind=wp), parameter :: Cf(3) = [0.4_wp,-0.3_wp,0.15_wp], W(3) = [0.25_wp,1.7_wp,9.0_wp]
  call Set_Geminal(3,W,Cf,Kernel_GG)
  call Check_All(3,W,Cf,Ref_GG)
end subroutine test_gg_contracted

subroutine test_gg_squared()
  ! f12**2 built by Set_Geminal_Squared vs. explicit double sum
  integer(kind=iwp) :: i, j
  real(kind=wp) :: C2(4), W2(4)
  real(kind=wp), parameter :: Cf(2) = [0.7_wp,-0.2_wp], W(2) = [0.5_wp,3.0_wp]
  do i=1,2
    do j=1,2
      W2(2*(i-1)+j) = W(i)+W(j)
      C2(2*(i-1)+j) = Cf(i)*Cf(j)
    end do
  end do
  call Set_Geminal(2,W,Cf,Kernel_GG)
  call Set_Geminal_Squared()
  call Check_All(4,W2,C2,Ref_GG)
end subroutine test_gg_squared

subroutine test_gg_sensitivity()
  ! negative control: a 1% change of the geminal exponent must be detected
  integer(kind=iwp) :: la, lc
  real(kind=wp) :: ErrMin
  call Set_Geminal(1,[0.8_wp],[One],Kernel_GG)
  Verbose = .false.
  ErrMin = huge(ErrMin)
  do la=0,lMax
    do lc=0,lMax
      ErrMin = min(ErrMin,Check_Shells(la,lc,1,[0.808_wp],[One],Ref_GG))
    end do
  end do
  Verbose = .true.
  call assert_true(ErrMin > 1.0e-4_wp,'perturbed reference not detected')
end subroutine test_gg_sensitivity

subroutine test_ggr_coulomb_limit()
  ! exp(-0*r12**2)/r12 = 1/r12: must reproduce Seward's Coulomb integrals
  integer(kind=iwp) :: la, lc, na, nc
  real(kind=wp) :: Err
  character(len=40) :: Msg
  real(kind=wp), allocatable :: OutC(:,:), OutF(:,:)
  call Set_Geminal(1,[Zero],[One],Kernel_GG_R)
  do la=0,lMax
    do lc=0,lMax
      na = nTri3_Elem1(la)-nTri3_Elem1(la-1)
      nc = nTri3_Elem1(lc)-nTri3_Elem1(lc-1)
      call mma_allocate(OutC,na,nc,label='OutC')
      call mma_allocate(OutF,na,nc,label='OutF')
      call Compute_Shells(la,lc,.false.,OutC)
      call Compute_Shells(la,lc,.true.,OutF)
      Err = maxval(abs(OutF-OutC))/max(maxval(abs(OutC)),1.0e-3_wp)
      write(Msg,'(a,i1,a,i1,a,es9.2)') 'la=',la,' lc=',lc,' relerr=',Err
      call assert_true(Err <= 1.0e-13_wp,trim(Msg))
      call mma_deallocate(OutC)
      call mma_deallocate(OutF)
    end do
  end do
end subroutine test_ggr_coulomb_limit

subroutine test_ggr_single()
  call Set_Geminal(1,[0.8_wp],[One],Kernel_GG_R)
  call Check_All(1,[0.8_wp],[One],Ref_GGR)
end subroutine test_ggr_single

subroutine test_ggr_contracted()
  real(kind=wp), parameter :: Cf(3) = [0.4_wp,-0.3_wp,0.15_wp], W(3) = [0.25_wp,1.7_wp,9.0_wp]
  call Set_Geminal(3,W,Cf,Kernel_GG_R)
  call Check_All(3,W,Cf,Ref_GGR)
end subroutine test_ggr_contracted

subroutine test_r2gg_single()
  call Set_Geminal(1,[0.8_wp],[One],Kernel_R2_GG)
  call Check_All(1,[0.8_wp],[One],Ref_R2GG)
end subroutine test_r2gg_single

subroutine test_r2gg_fd()
  ! r12**2 exp(-w r12**2) = -d/dw exp(-w r12**2), central difference of Rys_F12 itself
  integer(kind=iwp) :: la, lc, na, nc
  real(kind=wp) :: Err
  character(len=40) :: Msg
  real(kind=wp), allocatable :: Om(:,:), Op(:,:), R2(:,:)
  real(kind=wp), parameter :: h = 1.0e-3_wp, w = 0.8_wp
  do la=0,lMax
    do lc=0,lMax
      na = nTri3_Elem1(la)-nTri3_Elem1(la-1)
      nc = nTri3_Elem1(lc)-nTri3_Elem1(lc-1)
      call mma_allocate(Om,na,nc,label='Om')
      call mma_allocate(Op,na,nc,label='Op')
      call mma_allocate(R2,na,nc,label='R2')
      call Set_Geminal(1,[w-h],[One],Kernel_GG)
      call Compute_Shells(la,lc,.true.,Om)
      call Set_Geminal(1,[w+h],[One],Kernel_GG)
      call Compute_Shells(la,lc,.true.,Op)
      call Set_Geminal(1,[w],[One],Kernel_R2_GG)
      call Compute_Shells(la,lc,.true.,R2)
      Err = maxval(abs(R2-(Om-Op)/(Two*h)))/max(maxval(abs(R2)),1.0e-3_wp)
      write(Msg,'(a,i1,a,i1,a,es9.2)') 'la=',la,' lc=',lc,' relerr=',Err
      call assert_true(Err <= 1.0e-5_wp,trim(Msg))
      call mma_deallocate(Om)
      call mma_deallocate(Op)
      call mma_deallocate(R2)
    end do
  end do
end subroutine test_r2gg_fd

subroutine test_r2gg_dcomm()
  ! |grad_1 f12|**2 from Set_Geminal_DComm vs. explicit double sum
  integer(kind=iwp) :: i, j
  real(kind=wp) :: C2(4), W2(4)
  real(kind=wp), parameter :: Cf(2) = [0.7_wp,-0.2_wp], W(2) = [0.5_wp,3.0_wp]
  do i=1,2
    do j=1,2
      W2(2*(i-1)+j) = W(i)+W(j)
      C2(2*(i-1)+j) = Four*Cf(i)*Cf(j)*W(i)*W(j)
    end do
  end do
  call Set_Geminal(2,W,Cf,Kernel_GG)
  call Set_Geminal_DComm()
  call Check_All(4,W2,C2,Ref_R2GG)
end subroutine test_r2gg_dcomm

end module test_f12_gg_mod

program test_f12_gg

use fruit, only: fruit_finalize, fruit_summary, get_failed_count, init_fruit, run_test_case
use test_f12_gg_mod, only: init_quadratures, test_gg_contracted, test_gg_overlap_limit, test_gg_sensitivity, test_gg_single, &
                           test_gg_squared, test_ggr_contracted, test_ggr_coulomb_limit, test_ggr_single, test_quad_sanity, &
                           test_r2gg_dcomm, test_r2gg_fd, test_r2gg_single
use F12_Kernel_Data, only: Free_Geminal
use Sizes_of_Seward, only: S
use Definitions, only: iwp

implicit none
integer(kind=iwp) :: failed_count

call init_fruit()
call init_linalg()
call inimem()
call init_quadratures()
  ! Rys root/weight tables (as Seward does)
S%iAngMx = 4
call SetUp_RW(.true.,0)

call run_test_case(test_quad_sanity,'test_quad_sanity')
call run_test_case(test_gg_overlap_limit,'test_gg_overlap_limit')
call run_test_case(test_gg_single,'test_gg_single')
call run_test_case(test_gg_contracted,'test_gg_contracted')
call run_test_case(test_gg_squared,'test_gg_squared')
call run_test_case(test_gg_sensitivity,'test_gg_sensitivity')
call run_test_case(test_ggr_coulomb_limit,'test_ggr_coulomb_limit')
call run_test_case(test_ggr_single,'test_ggr_single')
call run_test_case(test_ggr_contracted,'test_ggr_contracted')
call run_test_case(test_r2gg_single,'test_r2gg_single')
call run_test_case(test_r2gg_fd,'test_r2gg_fd')
call run_test_case(test_r2gg_dcomm,'test_r2gg_dcomm')
call Free_Geminal()

call fruit_summary()
call fruit_finalize()
call get_failed_count(failed_count)

if (failed_count /= 0) error stop

end program test_f12_gg
