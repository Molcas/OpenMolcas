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

subroutine GeoDer(nAt,Cond,nTs,nS,Eps,Sphere,ISphe,Tessera,Q1,Q2,DerDM,Grd,DerTes,DerPunt,DerRad,DerCentr)

use PCM_alaska, only: lSA
use NAC, only: isNAC
use BLAS_wrappers, only: dgemv_
use LAPACK_wrappers, only: dgetrf_, dgetrs_
use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Zero, One, Two, Three, Half, Pi, Angstrom
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: nAt, nTs, nS, ISphe(nTs)
logical(kind=iwp), intent(in) :: Cond
real(kind=wp), intent(in) :: Eps, Sphere(4,nS), Tessera(4,nTs), Q1(2,nTs), Q2(2,nTs), DerTes(nTs,nAt,3), DerPunt(nTs,nAt,3,3), &
                             DerRad(nS,nAt,3), DerCentr(nS,nAt,3,3)
real(kind=wp), intent(out) :: DerDM(nTs,nTs), Grd(3,nAt)
integer(kind=iwp) :: IAtom, iTs, IXYZ, jTs
real(kind=wp) :: GeoGrd, Qi, Qj
real(kind=wp), allocatable :: DDiel(:,:), DerDDiel(:,:), Norm(:,:), WtDerArea(:), WtDerD(:,:), WtDerS(:,:)
real(kind=wp), parameter :: TPI = Two*Pi

! Compute the PCM geometric contribution to gradients

Grd(:,:) = Zero
DerDM(:,:) = Zero

! Avoid division by zero
! Note that the ASC (Q1 and Q2) should be zero if Eps = One, so Grd is zero accordingly
if (abs(Eps-One) <= 1.0e-10_wp) return

! For the dielectric model (IEF-PCM). See Prep_Diel_
if (.not. Cond) then
  call mma_allocate(DDiel,nTs,nTs,label='DDiel')
  call mma_allocate(DerDDiel,nTs,nTs,label='DerDDiel')
  call mma_allocate(Norm,3,nTs,label='Norm')
  call mma_allocate(WtDerArea,nTs,label='WtDerArea')
  call mma_allocate(WtDerD,nTs,nTs,label='WtDerD')
  call mma_allocate(WtDerS,nTs,nTs,label='WtDerS')
  call Prep_Diel_()
end if

do IAtom=1,nAt
  do IXYZ=1,3
    if (.not. Cond) then
      ! Dielectric model
      ! DerDM: derivative of S
      call DerD(IAtom,IXYZ,Tessera,ISphe,DerDM,DerTes,DerPunt,DerCentr,nTs,nAt,nS)
      ! DerDDiel: derivative of D
      ! DerTes: derivative of A
      call DerD_Diel_(IAtom,IXYZ)
      GeoGrd = sum(WtDerS(:,:)*DerDM(:,:))+sum(WtDerD(:,:)*DerDDiel(:,:))+sum(WtDerArea(:)*DerTes(:,IAtom,IXYZ))/Angstrom
    else
      ! Conductor model
      GeoGrd = Zero
      call DerD(IAtom,IXYZ,Tessera,ISphe,DerDM,DerTes,DerPunt,DerCentr,nTs,nAt,nS)
      if (lSA) then
        !! For SA-CASSCF, q^N*dC/dR*q^N/2 + q^SS*dC/dR*q^SA + q^SS*dC/dR*q^N - q^SA*dC/dR*q^SA/2
        if (isNAC) then
          do iTs=1,nTs
            do jTs=1,nTs
              GeoGrd = GeoGrd+Two*(Q1(1,iTs)+Q1(2,iTs))*Q2(2,jTs)*DerDM(iTs,jTs)
            end do
          end do
        else
          do iTs=1,nTs
            do jTs=1,nTs
              GeoGrd = GeoGrd+ &
                       (Q1(1,iTs)*Q2(1,jTs)+Two*Q1(2,iTs)*Q2(2,jTs)+Two*Q1(1,iTs)*Q2(2,jTs)-Q1(2,iTs)*Q1(2,jTs))*DerDM(iTs,jTs)
            end do
          end do
        end if
      else
        !! otherwise, Q1 = Q2
        do iTs=1,nTs
          Qi = Q1(1,iTs)+Q1(2,iTs)
          do jTs=1,nTs
            Qj = Q2(1,jTs)+Q2(2,jTs)
            GeoGrd = GeoGrd+Qi*DerDM(iTs,jTs)*Qj
          end do
        end do
      end if
      GeoGrd = GeoGrd*Eps/(Eps-One)
    end if
    Grd(IXYZ,IAtom) = GeoGrd*Half
  end do
end do

if (.not. Cond) then
  call mma_deallocate(DDiel)
  call mma_deallocate(DerDDiel)
  call mma_deallocate(Norm)
  call mma_deallocate(WtDerArea)
  call mma_deallocate(WtDerD)
  call mma_deallocate(WtDerS)
end if

contains

subroutine Prep_Diel_()

  ! Weights of dS (WtDerS), dD (WtDerD) and dA (WtDerArea) for the dielectric model (IEF-PCM);
  ! dS, dD, and dA enter through the derivatives of T = f*S - S*A*D/(2*pi) and R = D^T*A/(2*pi) - 1.
  ! The contribution is q_L^T*dC*q_R/2 summed over the pairs of charges with q = -C^-1*V and C = eps/(eps-1)*S (for C-PCM).
  ! Here, for IEF-PCM, C = -Q_s^-1 = -[(Q+Q^T)/2]^-1 with Q = T^-1*R, so q_L^T*dC*q_R = V_L^T*dQ_s*V_R
  ! After some transformations, the derivative contributions are written with dS, dD, and dA:
  !   V_L^T*dQ*V_R = y^T*dR*V_R - y^T*dT*u
  !                = y^T*dS*(-f*u + A*D*u/(2*pi))
  !                + ((A*V_R)^T*dD*y + (A*S*y)^T*dD*u)/(2*pi)
  !                + ((D*y)^T*dA*V_R + (S*y)^T*dA*(D*u))/(2*pi) with y = T^-T*V_L and u = T^-1*R*V_R.
  ! Since Q_s is the symmetrized Q, V_L <-> V_R is also considered and is multiplied by 1/2.

  integer(kind=iwp) :: info, iPair, iTs_, jTs_, k, nPair
  real(kind=wp) :: Fac
  integer(kind=iwp), allocatable :: iPiv(:)
  real(kind=wp), allocatable :: DUVec(:), DYVec(:), QMat(:,:), RMat(:,:), Scr(:), SDMat(:,:), SMat(:,:), SYVec(:), TMat(:,:), &
                                UVec(:), VL(:,:), VR(:,:), YVec(:)

  call mma_allocate(QMat,nTs,nTs,label='QMat')
  call mma_allocate(SMat,nTs,nTs,label='SMat')
  call mma_allocate(SDMat,nTs,nTs,label='SDMat')
  call mma_allocate(TMat,nTs,nTs,label='TMat')
  call mma_allocate(RMat,nTs,nTs,label='RMat')
  ! Construct QMat, SMat, SDMat, TMat, and RMat
  call MatPCM(nTs,Eps,Cond,ISphe,Sphere,Tessera,QMat,SMat,SDMat,TMat,RMat)
  call mma_deallocate(SDMat)
  do k=1,nTs
    ! D matrix of the dielectric model (DMat in MatPCM) recovered from R
    ! Tessera(4,:) = area (A)
    DDiel(k,:) = TPI*RMat(:,k)/Tessera(4,k)
    DDiel(k,k) = DDiel(k,k)+TPI/Tessera(4,k)
    ! normals of the tesserae
    Norm(:,k) = (Tessera(1:3,k)-Sphere(1:3,ISphe(k)))/Sphere(4,ISphe(k))
  end do

  ! Pairs of the charges (q_L and q_R)
  call mma_allocate(VL,nTs,4,label='VL')
  call mma_allocate(VR,nTs,4,label='VR')
  if (lSA) then
    if (isNAC) then
      ! 2*(Q1(1)+Q1(2))*Q2(2)
      nPair = 1
      VL(:,1) = Q1(1,:)+Q1(2,:)
      VR(:,1) = Two*Q2(2,:)
    else
      ! Q1(1)*Q2(1) + 2*Q1(2)*Q2(2) + 2*Q1(1)*Q2(2) - Q1(2)*Q1(2)
      nPair = 2
      VL(:,1) = Q1(1,:)
      VR(:,1) = Q2(1,:)+Two*Q2(2,:)
      VL(:,2) = Q1(2,:)
      VR(:,2) = Two*Q2(2,:)-Q1(2,:)
    end if
  else
    nPair = 1
    VL(:,1) = Q1(1,:)+Q1(2,:)
    VR(:,1) = Q2(1,:)+Q2(2,:)
  end if

  ! Calculate V = Q_s^-1*q
  call mma_allocate(iPiv,nTs,label='iPiv')
  call dgetrf_(nTs,nTs,QMat,nTs,iPiv,info)
  call dgetrs_('N',nTs,nPair,QMat,nTs,iPiv,VL,nTs,info)
  call dgetrs_('N',nTs,nPair,QMat,nTs,iPiv,VR,nTs,info)
  call mma_deallocate(iPiv)
  call mma_deallocate(QMat)

  ! Q_s is the symmetrized Q, so V_L^T*dQ_s*V_R = (V_L^T*dQ*V_R + V_R^T*dQ*V_L)/2
  VL(:,nPair+1:2*nPair) = VR(:,1:nPair)
  VR(:,nPair+1:2*nPair) = VL(:,1:nPair)
  nPair = 2*nPair

  call mma_allocate(DUVec,nTs,label='DUVec')
  call mma_allocate(DYVec,nTs,label='DYVec')
  call mma_allocate(Scr,nTs,label='Scr')
  call mma_allocate(SYVec,nTs,label='SYVec')
  call mma_allocate(UVec,nTs,label='UVec')
  call mma_allocate(YVec,nTs,label='YVec')
  Fac = (Eps+One)/(Eps-One)
  WtDerS(:,:) = Zero  ! (1/2)*sum_{LR} y_i*(-f*u_j + a_j*(D*u)_j/(2*pi))
  WtDerD(:,:) = Zero  ! (1/2)*sum_{LR} a_i*(V_R,i*y_j + (S*y)_i*u_j)/(2*pi)
  WtDerArea(:) = Zero ! (1/2)*sum_{LR} ((D*y)_i*V_{R,i} + (S*y)_i*(D*u)_i)/(2*pi)
  do iPair=1,nPair
    ! y = T^-T*V_L and u = T^-1*R*V_R (TMat is T^-1)
    call dgemv_('T',nTs,nTs,One,TMat,nTs,VL(:,iPair),1,Zero,YVec,1)
    call dgemv_('N',nTs,nTs,One,RMat,nTs,VR(:,iPair),1,Zero,Scr,1)
    call dgemv_('N',nTs,nTs,One,TMat,nTs,Scr,1,Zero,UVec,1)
    ! S*y, D*y, and D*u
    call dgemv_('N',nTs,nTs,One,SMat,nTs,YVec,1,Zero,SYVec,1)
    call dgemv_('N',nTs,nTs,One,DDiel,nTs,YVec,1,Zero,DYVec,1)
    call dgemv_('N',nTs,nTs,One,DDiel,nTs,UVec,1,Zero,DUVec,1)
    do jTs_=1,nTs
      do iTs_=1,nTs
        ! dS from -y^T*dT*u
        WtDerS(iTs_,jTs_) = WtDerS(iTs_,jTs_)+Half*YVec(iTs_)*(-Fac*UVec(jTs_)+Tessera(4,jTs_)*DUVec(jTs_)/TPI)
        ! dD from y^T*dR*V_R and -y^T*dT*u
        WtDerD(iTs_,jTs_) = WtDerD(iTs_,jTs_)+Half*Tessera(4,iTs_)*(VR(iTs_,iPair)*YVec(jTs_)+SYVec(iTs_)*UVec(jTs_))/TPI
      end do
    end do
    ! dA from y^T*dR*V_R and -y^T*dT*u
    WtDerArea(:) = WtDerArea(:)+Half*(DYVec(:)*VR(:,iPair)+SYVec(:)*DUVec(:))/TPI
  end do
  call mma_deallocate(DUVec)
  call mma_deallocate(DYVec)
  call mma_deallocate(RMat)
  call mma_deallocate(Scr)
  call mma_deallocate(SMat)
  call mma_deallocate(SYVec)
  call mma_deallocate(TMat)
  call mma_deallocate(UVec)
  call mma_deallocate(VL)
  call mma_deallocate(VR)
  call mma_deallocate(YVec)

end subroutine Prep_Diel_

subroutine DerD_Diel_(IAt,IXYZ_)

  ! Derivative of the D matrix of the dielectric model (see MatPCM) with respect to the coordinate IXYZ_ of atom IAt.

  integer(kind=iwp), intent(in) :: IAt, IXYZ_
  integer(kind=iwp) :: iTs_, jTs_
  real(kind=wp) :: dRIJ(3), RdR, RIJ(3), RIJ2
  real(kind=wp), allocatable :: dArea(:), dNorm(:,:), dPos(:,:)

  call mma_allocate(dArea,nTs,Label='dArea')
  call mma_allocate(dNorm,3,nTs,Label='dNorm')
  call mma_allocate(dPos,3,nTs,Label='dPos')

  do iTs_=1,nTs
    ! derivative of the position of tessera
    dPos(:,iTs_) = DerPunt(iTs_,IAt,IXYZ_,:)+DerCentr(ISphe(iTs_),IAt,IXYZ_,:)
    ! derivative of the unit normal
    dNorm(:,iTs_) = (DerPunt(iTs_,IAt,IXYZ_,:)-Norm(:,iTs_)*DerRad(ISphe(iTs_),IAt,IXYZ_))/Sphere(4,ISphe(iTs_))
    ! derivative of the area
    dArea(iTs_) = DerTes(iTs_,IAt,IXYZ_)/Angstrom
  end do

  do jTs_=1,nTs
    DerDDiel(jTs_,jTs_) = Zero
    do iTs_=1,nTs
      if (iTs_ == jTs_) cycle
      RIJ(:) = Tessera(1:3,iTs_)-Tessera(1:3,jTs_)
      dRIJ(:) = dPos(:,iTs_)-dPos(:,jTs_)
      RIJ2 = sum(RIJ(:)**2)
      RdR = sum(RIJ(:)*dRIJ(:))
      DerDDiel(iTs_,jTs_) = (-sum(dRIJ(:)*Norm(:,iTs_)+RIJ(:)*dNorm(:,iTs_))+Three*sum(RIJ(:)*Norm(:,iTs_))*RdR/RIJ2)/ &
                           (RIJ2*sqrt(RIJ2))
      DerDDiel(jTs_,jTs_) = DerDDiel(jTs_,jTs_)-DerDDiel(iTs_,jTs_)*Tessera(4,iTs_)-DDiel(iTs_,jTs_)*dArea(iTs_)
    end do
    DerDDiel(jTs_,jTs_) = (DerDDiel(jTs_,jTs_)-DDiel(jTs_,jTs_)*dArea(jTs_))/Tessera(4,jTs_)
  end do

  call mma_deallocate(dArea)
  call mma_deallocate(dNorm)
  call mma_deallocate(dPos)

end subroutine DerD_Diel_

end subroutine GeoDer
