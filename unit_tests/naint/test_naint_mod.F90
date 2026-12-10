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

! Unit tests for the nuclear attraction kernel NAInt.
!
! The kernel is called directly, for primitive cartesian gaussians in
! C1 symmetry, with a small set of nuclei in Basis_Info, and compared
! with a reference computed with the McMurchie-Davidson scheme and an
! independent Boys function, i.e. without the Rys quadrature, its
! tables or the horizontal recurrence of the kernel.

module test_naint_mod

use fruit, only: assert_true
use Index_Functions, only: C_Ind, nTri_Elem1
use Basis_Info, only: Basis_Info_Free, Basis_Info_Init, dbsc, Gaussian_Type, iCnttp_Dummy, mGaussian_Type, nCnttp, Nuclear_Model, &
                      Point_Charge
use Center_Info, only: Center_Info_Free, Center_Info_Init, dc, n_dc
use NDDO, only: oneel_NDDO
use Prgm, only: PrgmFree, PrgmInitC
use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Zero, One, Two, Three, Four, Five, Six, Half, Pi
use Definitions, only: wp, iwp, u6

implicit none
private

integer(kind=iwp), parameter :: lMax = 3, nCnttp_Test = 4, nRysMax = 5
! Relative tolerances, measured errors are below 2e-15 with the vRysRW
! tables and below 1e-12 with RtsWgh (NoTab).
real(kind=wp), parameter :: TolNoTab = 1.0e-11_wp, TolTab = 1.0e-13_wp

! A deliberately asymmetric setup: nAlpha /= nBeta, A and B differ in
! all three coordinates.
real(kind=wp), parameter :: A(3) = [0.1_wp,-0.3_wp,0.7_wp], Alpha(2) = [1.3_wp,0.27_wp], B(3) = [-0.5_wp,0.4_wp,0.2_wp], &
                            Beta(3) = [2.1_wp,0.6_wp,0.15_wp]

! The nuclei, one row per center type:
!  1: two centers, the second on top of A
!  2: zero charge, contributes nothing (not a test of the skip)
!  3: a center far away, T = Zeta*|P-C|^2 beyond the tabulated range
!  4: the dummy center type, must be skipped
integer(kind=iwp), parameter :: nCntr(nCnttp_Test) = [2,1,1,1]
real(kind=wp), parameter :: Charge(nCnttp_Test) = [Three,Zero,One,Two], &
                            Coor_1(3,2) = reshape([0.3_wp,0.25_wp,-0.6_wp,A(1),A(2),A(3)],[3,2]), &
                            Coor_2(3) = [-0.4_wp,-0.7_wp,0.5_wp], Coor_3(3) = [Five,-Six,Four], &
                            Coor_4(3) = [0.2_wp,0.1_wp,0.3_wp], ExpNuc(nCnttp_Test) = [1.7_wp,0.9_wp,4.0e3_wp,1.1_wp], &
                            w_mGauss(nCnttp_Test) = [0.6_wp,0.4_wp,1.0_wp,0.8_wp]

public :: free_naint_state, init_naint_state, test_gaussian, test_mgaussian, test_nddo, test_notab, test_point_charge, &
          test_point_charge_same_center

contains

!> Set the module state NAInt depends on: C1 symmetry, the nuclei in
!> Basis_Info and Center_Info, and the Rys roots and weights.
subroutine init_naint_state()
  use Symmetry_Info, only: iChTbl, iOper, nIrrep
  use Sizes_of_Seward, only: S
  use Her_RW, only: nPrp
  use rmat, only: RMat_Type_Integrals
  use dcr_mod, only: DCR_Init
  integer(kind=iwp) :: i

  nIrrep = 1
  iOper(0) = 0
  iChTbl(0,0) = 1
  RMat_Type_Integrals = .false.
  oneel_NDDO = .false.
  call DCR_Init()

  nCnttp = nCnttp_Test
  call Basis_Info_Init()
  do i=1,nCnttp
    dbsc(i)%nCntr = nCntr(i)
    dbsc(i)%Charge = Charge(i)
    dbsc(i)%ExpNuc = ExpNuc(i)
    dbsc(i)%w_mGauss = w_mGauss(i)
    call mma_allocate(dbsc(i)%Coor_Hidden,3,nCntr(i),label='dbsc:C')
    dbsc(i)%Coor => dbsc(i)%Coor_Hidden(:,:)
  end do
  dbsc(1)%Coor(:,:) = Coor_1(:,:)
  dbsc(2)%Coor(:,1) = Coor_2(:)
  dbsc(3)%Coor(:,1) = Coor_3(:)
  dbsc(4)%Coor(:,1) = Coor_4(:)
  iCnttp_Dummy = 4

  n_dc = sum(nCntr)
  call Center_Info_Init()
  do i=1,n_dc
    dc(i)%nStab = 1
    dc(i)%iStab(0) = 0
  end do

  call PrgmInitC('seward',6)
  ! SetUpR needs Hermite roots of order 2*nRysMax = 10 <= MaxHer = 4*iAngMx+4 = 16
  nPrp = 4
  S%iAngMx = lMax
  call SetHer(0)
  call SetUpR(nRysMax)

end subroutine init_naint_state

subroutine free_naint_state()
  call CloseR()
  call Free_HerRW()
  call PrgmFree()
  call Center_Info_Free()
  call Basis_Info_Free()

end subroutine free_naint_state

subroutine test_point_charge()
  call check_naint(A,B,Point_Charge,.false.,.false.)
end subroutine test_point_charge

subroutine test_point_charge_same_center()
  call check_naint(A,A,Point_Charge,.false.,.false.)
end subroutine test_point_charge_same_center

!> The roots and weights from RtsWgh in place of the vRysRW tables.
subroutine test_notab()
  call check_naint(A,B,Point_Charge,.true.,.false.)
end subroutine test_notab

!> Only the nuclei on A or B contribute.
subroutine test_nddo()
  call check_naint(A,B,Point_Charge,.false.,.true.)
end subroutine test_nddo

subroutine test_gaussian()
  call check_naint(A,B,Gaussian_Type,.false.,.false.)
  call check_naint(A,A,Gaussian_Type,.false.,.false.)
end subroutine test_gaussian

subroutine test_mgaussian()
  call check_naint(A,B,mGaussian_Type,.false.,.false.)
  call check_naint(A,A,mGaussian_Type,.false.,.false.)
end subroutine test_mgaussian

!> Compare NAInt with the reference for all la, lb <= lMax.
subroutine check_naint(RA,RB,Model,Tab_Off,NDDO_On)
  use Gateway_global, only: NoTab
  real(kind=wp), intent(in) :: RA(3), RB(3)
  integer(kind=iwp), intent(in) :: Model
  logical(kind=iwp), intent(in) :: Tab_Off, NDDO_On
  integer(kind=iwp) :: la, lb
  real(kind=wp), allocatable :: Ref(:,:,:), rFinal(:,:,:,:)

  Nuclear_Model = Model
  NoTab = Tab_Off
  oneel_NDDO = NDDO_On
  do la=0,lMax
    do lb=0,lMax
      call run_naint(RA,RB,la,lb,rFinal)
      call mma_allocate(Ref,size(Alpha,kind=iwp)*size(Beta,kind=iwp),nTri_Elem1(la),nTri_Elem1(lb),label='Ref')
      call reference(la,lb,Model,NDDO_On,RA,RB,Ref)
      call compare(Model,Tab_Off,NDDO_On,la,lb,rFinal(:,:,:,1),Ref)
      call mma_deallocate(rFinal)
      call mma_deallocate(Ref)
    end do
  end do
  Nuclear_Model = Point_Charge
  NoTab = .false.
  oneel_NDDO = .false.

end subroutine check_naint

!> Call NAInt the way OneEl_IJ does, for one pair of primitive shells.
subroutine run_naint(RA,RB,la,lb,rFinal)
  use Integral_Interfaces, only: int_kernel, int_mem
  real(kind=wp), intent(in) :: RA(3), RB(3)
  integer(kind=iwp), intent(in) :: la, lb
  real(kind=wp), allocatable, intent(out) :: rFinal(:,:,:,:)
  integer(kind=iwp) :: iChO(1), iStabM(0:0), lOper(1), Mem, nAlpha, nBeta, nHer, nZeta
  real(kind=wp) :: CoorO(3,1), PtChrg(1)
  real(kind=wp), allocatable :: Array(:), P(:,:), rKappa(:), Zeta(:), ZInv(:)
  procedure(int_kernel) :: NAInt
  procedure(int_mem) :: NAMem

  nAlpha = size(Alpha,kind=iwp)
  nBeta = size(Beta,kind=iwp)
  nZeta = nAlpha*nBeta
  call NAMem(nHer,Mem,la,lb,0)
  call mma_allocate(Zeta,nZeta,label='Zeta')
  call mma_allocate(ZInv,nZeta,label='ZInv')
  call mma_allocate(rKappa,nZeta,label='rKappa')
  call mma_allocate(P,nZeta,3,label='P')
  call mma_allocate(Array,nZeta*Mem,label='Array')
  call mma_allocate(rFinal,nZeta,nTri_Elem1(la),nTri_Elem1(lb),1,label='rFinal')
  call ZXia(Zeta,ZInv,nAlpha,nBeta,Alpha,Beta)
  call Setup1(Alpha,nAlpha,Beta,nBeta,RA,RB,rKappa,P,ZInv)

  lOper(1) = 1
  iChO(1) = 0
  iStabM(0) = 0
  CoorO(:,1) = Zero
  PtChrg(1) = Zero
  Array(:) = Zero

  call NAInt(Alpha,nAlpha,Beta,nBeta,Zeta,ZInv,rKappa,P,rFinal,nZeta,1,1,la,lb,RA,RB,nHer,Array,Mem,CoorO,0,lOper,iChO,iStabM,1, &
             PtChrg,1,0)

  call mma_deallocate(Zeta)
  call mma_deallocate(ZInv)
  call mma_deallocate(rKappa)
  call mma_deallocate(P)
  call mma_deallocate(Array)

end subroutine run_naint

!> -sum_C Q_C <a|V_C|b> for all cartesian components of la and lb.
subroutine reference(la,lb,Model,NDDO_On,RA,RB,Ref)
  integer(kind=iwp), intent(in) :: la, lb, Model
  logical(kind=iwp), intent(in) :: NDDO_On
  real(kind=wp), intent(in) :: RA(3), RB(3)
  real(kind=wp), intent(out) :: Ref(:,:,:)
  integer(kind=iwp) :: iA, iB, iCnt, iCnttp, iZeta, nA
  real(kind=wp) :: RC(3)

  nA = size(Alpha,kind=iwp)
  Ref(:,:,:) = Zero
  ! type 2 has zero charge, type 4 is the dummy
  do iCnttp=1,3,2
    do iCnt=1,nCntr(iCnttp)
      if (iCnttp == 1) then
        RC(:) = Coor_1(:,iCnt)
      else
        RC(:) = Coor_3(:)
      end if
      if (NDDO_On .and. (.not. (all(RC == RA) .or. all(RC == RB)))) cycle
      do iB=1,size(Beta,kind=iwp)
        do iA=1,nA
          iZeta = iA+(iB-1)*nA
          call add_center(la,lb,Model,Alpha(iA),Beta(iB),RA,RB,RC,-Charge(iCnttp),ExpNuc(iCnttp),w_mGauss(iCnttp), &
                          Ref(iZeta,:,:))
        end do
      end do
    end do
  end do

end subroutine reference

!> Add Q <a|V_C|b> for one primitive pair, with V_C the potential of a
!> point charge, a normalized gaussian charge of exponent Eta, or the
!> modified gaussian N (1+w r^2) exp(-Eta r^2) at C, by the
!> McMurchie-Davidson scheme. For the gaussian charges the potential is
!> the one of a point charge with the exponent p replaced by
!> p*Eta/(p+Eta); the r^2 term of the modified gaussian is
!> (Lambda_200+Lambda_020+Lambda_002)/(4 Eta^2)+3/(2 Eta) Lambda_000 in
!> Hermite gaussians, which adds R_{t+2,u,v}, etc.
subroutine add_center(la,lb,Model,a,b,RA,RB,RC,Q,Eta,w,Ref)
  integer(kind=iwp), intent(in) :: la, lb, Model
  real(kind=wp), intent(in) :: a, b, RA(3), RB(3), RC(3), Q, Eta, w
  real(kind=wp), intent(inout) :: Ref(:,:)
  integer(kind=iwp) :: ipa, ipb, ixa, ixb, iya, iyb, iza, izb, nR, t, u, v
  real(kind=wp) :: Ex(0:lMax,0:lMax,0:2*lMax), Ey(0:lMax,0:lMax,0:2*lMax), Ez(0:lMax,0:lMax,0:2*lMax), Fact, p, &
                   R(0:2*lMax+2,0:2*lMax+2,0:2*lMax+2), rAlpha, RP(3), Rw, Sum_tuv, Va

  p = a+b
  RP(:) = (a*RA(:)+b*RB(:))/p
  call Hermite_E(la,lb,a,b,RA(1),RB(1),Ex)
  call Hermite_E(la,lb,a,b,RA(2),RB(2),Ey)
  call Hermite_E(la,lb,a,b,RA(3),RB(3),Ez)
  nR = la+lb
  if (Model == Point_Charge) then
    rAlpha = p
    Fact = Two*Pi/p
    Rw = Zero
  else
    rAlpha = p*Eta/(p+Eta)
    Fact = Two*Pi/p*sqrt(Eta/(p+Eta))
    Rw = Zero
    if (Model == mGaussian_Type) then
      nR = nR+2
      Fact = Fact/(One+Three*w/(Two*Eta))
      Rw = w/(Four*Eta**2)
    end if
  end if
  call Hermite_R(nR,rAlpha,RP(:)-RC(:),R)

  do ixa=la,0,-1
    do iya=la-ixa,0,-1
      iza = la-ixa-iya
      ipa = C_Ind(la,ixa,iza)
      do ixb=lb,0,-1
        do iyb=lb-ixb,0,-1
          izb = lb-ixb-iyb
          ipb = C_Ind(lb,ixb,izb)
          Va = Zero
          do t=0,ixa+ixb
            do u=0,iya+iyb
              do v=0,iza+izb
                Sum_tuv = R(t,u,v)
                if (Model == mGaussian_Type) Sum_tuv = (One+Three*w/(Two*Eta))*R(t,u,v)+Rw*(R(t+2,u,v)+R(t,u+2,v)+R(t,u,v+2))
                Va = Va+Ex(ixa,ixb,t)*Ey(iya,iyb,u)*Ez(iza,izb,v)*Sum_tuv
              end do
            end do
          end do
          Ref(ipa,ipb) = Ref(ipa,ipb)+Q*Fact*Va
        end do
      end do
    end do
  end do

end subroutine add_center

!> Hermite expansion coefficients E(i,j,t) of
!> (x-A)^i (x-B)^j exp(-a(x-A)^2-b(x-B)^2) in Lambda_t about P.
subroutine Hermite_E(la,lb,a,b,RA,RB,E)
  integer(kind=iwp), intent(in) :: la, lb
  real(kind=wp), intent(in) :: a, b, RA, RB
  real(kind=wp), intent(out) :: E(0:lMax,0:lMax,0:2*lMax)
  integer(kind=iwp) :: i, j, t
  real(kind=wp) :: p, PA, PB

  p = a+b
  PA = (a*RA+b*RB)/p-RA
  PB = (a*RA+b*RB)/p-RB
  E(:,:,:) = Zero
  E(0,0,0) = exp(-a*b/p*(RA-RB)**2)
  do i=0,la
    do j=0,lb
      if ((i == 0) .and. (j == 0)) cycle
      do t=0,i+j
        if (i > 0) then
          E(i,j,t) = PA*E(i-1,j,t)
          if (t > 0) E(i,j,t) = E(i,j,t)+Half/p*E(i-1,j,t-1)
          if (t < i+j-1) E(i,j,t) = E(i,j,t)+real(t+1,kind=wp)*E(i-1,j,t+1)
        else
          E(i,j,t) = PB*E(i,j-1,t)
          if (t > 0) E(i,j,t) = E(i,j,t)+Half/p*E(i,j-1,t-1)
          if (t < i+j-1) E(i,j,t) = E(i,j,t)+real(t+1,kind=wp)*E(i,j-1,t+1)
        end if
      end do
    end do
  end do

end subroutine Hermite_E

!> Hermite Coulomb integrals R(t,u,v) = R^0_tuv(rAlpha,PC), t+u+v <= nR.
subroutine Hermite_R(nR,rAlpha,PC,R)
  integer(kind=iwp), intent(in) :: nR
  real(kind=wp), intent(in) :: rAlpha, PC(3)
  real(kind=wp), intent(out) :: R(0:2*lMax+2,0:2*lMax+2,0:2*lMax+2)
  integer(kind=iwp) :: n, t, u, v
  real(kind=wp) :: Rn(0:nR,0:nR,0:nR,0:nR), T_Arg

  Rn(:,:,:,:) = Zero
  T_Arg = rAlpha*sum(PC(:)**2)
  do n=0,nR
    Rn(0,0,0,n) = (-Two*rAlpha)**n*Boys(n,T_Arg)
  end do
  do v=0,nR
    do u=0,nR-v
      do t=0,nR-u-v
        do n=0,nR-t-u-v
          if (t > 0) then
            Rn(t,u,v,n) = PC(1)*Rn(t-1,u,v,n+1)
            if (t > 1) Rn(t,u,v,n) = Rn(t,u,v,n)+real(t-1,kind=wp)*Rn(t-2,u,v,n+1)
          else if (u > 0) then
            Rn(t,u,v,n) = PC(2)*Rn(t,u-1,v,n+1)
            if (u > 1) Rn(t,u,v,n) = Rn(t,u,v,n)+real(u-1,kind=wp)*Rn(t,u-2,v,n+1)
          else if (v > 0) then
            Rn(t,u,v,n) = PC(3)*Rn(t,u,v-1,n+1)
            if (v > 1) Rn(t,u,v,n) = Rn(t,u,v,n)+real(v-1,kind=wp)*Rn(t,u,v-2,n+1)
          end if
        end do
      end do
    end do
  end do
  R(:,:,:) = Zero
  R(0:nR,0:nR,0:nR) = Rn(:,:,:,0)

end subroutine Hermite_R

!> The Boys function F_n(T), by its series of positive terms for small
!> T and by upward recursion from erf for large T.
function Boys(n,T)
  real(kind=wp) :: Boys
  integer(kind=iwp), intent(in) :: n
  real(kind=wp), intent(in) :: T
  integer(kind=iwp) :: i
  real(kind=wp) :: Term

  if (T < 30.0_wp) then
    Term = One/real(2*n+1,kind=wp)
    Boys = Term
    i = 0
    do
      i = i+1
      Term = Term*Two*T/real(2*n+2*i+1,kind=wp)
      Boys = Boys+Term
      if ((Term < epsilon(One)*1.0e-2_wp*Boys) .and. (real(2*n+2*i+1,kind=wp) > Two*T)) exit
    end do
    Boys = exp(-T)*Boys
  else
    Boys = Half*sqrt(Pi/T)*erf(sqrt(T))
    do i=0,n-1
      Boys = (real(2*i+1,kind=wp)*Boys-exp(-T))/(Two*T)
    end do
  end if

end function Boys

subroutine compare(Model,Tab_Off,NDDO_On,la,lb,rFinal,Ref)
  integer(kind=iwp), intent(in) :: Model, la, lb
  logical(kind=iwp), intent(in) :: Tab_Off, NDDO_On
  real(kind=wp), intent(in) :: rFinal(:,:,:), Ref(:,:,:)
  real(kind=wp) :: Err, Scl, Tol
  logical(kind=iwp) :: ok

  Tol = merge(TolNoTab,TolTab,Tab_Off)
  Scl = max(One,maxval(abs(Ref)))
  Err = maxval(abs(rFinal-Ref))
  ! a zero reference would make the test meaningless
  ok = (maxval(abs(Ref)) > Zero) .and. (Err <= Tol*Scl)
  if (.not. ok) write(u6,'(A,I2,2(A,L2),2(A,I2),2(A,ES10.3))') 'NAInt: model=',Model,' NoTab=',Tab_Off,' NDDO=',NDDO_On,' la=',la, &
                                                               ' lb=',lb,' max error=',Err,' scale=',Scl
  call assert_true(ok)

end subroutine compare

end module test_naint_mod
