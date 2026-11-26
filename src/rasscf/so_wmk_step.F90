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
!  SO_WMK_Step
!
!> @brief
!>   Development orbital step of the two-step optimizer: the micro-
!>   iterations of the Werner-Meyer-Knowles method, uncoupled
!>   (Kreplin, Knowles, Werner 2019, Sec. II-III), dense, small systems
!>   (MOLCAS_SO_STEP=WMK).
!>
!> @details
!> With the integrals of the current orbitals C0 fixed:
!>  1. internal optimization: CI coefficients and the inactive-active
!>     rotations with the exact energy (only occupied orbitals mix, so the
!>     stored integrals are rotated exactly, Eq. 27);
!>  2. micro-iterations: alternate an orbital step (augmented Hessian on
!>     E^(2)(T) for fixed densities, at U = 1 + T, U <- U exp(dR)) and a CI
!>     step with the second-order active-space Hamiltonian H^(2)(T), within
!>     a trust region for T adapted from actual/predicted energy changes.
!> The new orbitals are C0 U_int U. The CI solver is reached only through
!> the AS_Solver interface. The macroiteration around it (new integrals,
!> CI) is the two-step loop of RASSCF; SXCTL still does the bookkeeping.

module SO_WMK_Step

use MCSCF_Optimizer, only: Orbital_Step_t
use Definitions, only: wp, iwp, u6

implicit none
private

type, extends(Orbital_Step_t) :: WMK_Step_t
  real(kind=wp) :: Trust = 0.3_wp             !< largest element of one micro step dR
  real(kind=wp) :: Trust_Tot = 0.5_wp         !< largest element of T = U - 1 in a macroiteration
  real(kind=wp) :: E_Prev = 0.0_wp, E_Pred = 0.0_wp  !< energy and predicted E^(2) of the previous macroiteration
  logical(kind=iwp) :: Have_Prev = .false., At_Boundary = .false.
  integer(kind=iwp) :: Max_Micro = 30, Max_Internal = 10
contains
  procedure :: step => WMK_Step
  procedure :: label => WMK_Label
end type WMK_Step_t

public :: SO_WMK_Requested, WMK_Step_t

contains

function SO_WMK_Requested() result(Res)
  logical(kind=iwp) :: Res
  character(len=8) :: Val
  integer(kind=iwp) :: Length, iStat
  call get_environment_variable('MOLCAS_SO_STEP',Val,Length,iStat)
  Res = (iStat == 0) .and. ((Val(1:3) == 'WMK') .or. (Val(1:3) == 'wmk'))
end function SO_WMK_Requested

subroutine WMK_Step(this,CMO,OCC,D,P,PA,FI,FA,D1A,THMAX,IFINAL)
  use SO_Dense, only: nOrbT, SO_Dense_Free, SO_Dense_Setup, SO_E2_Orbital, SO_Gradient_T, SO_HessVec_T, SO_Orbitals, SO_Pack_H2, &
                      SO_Rotate_Integrals, SO_Set_Densities, SO_Supported, SymOf, Typ
  use SO_Check_Mod, only: SO_Check_Requested
  use AS_Solver, only: AS_Info_t, AS_Problem_t
  use RAS_Solver, only: Problem, Solver, Solver_State_RDMs
  use rasscf_global, only: iRoot, lRoots, NAC, NACPAR, NACPR2, nRoots, Weight
  use CI_Input, only: NACTEL
  use SO_Integrals, only: nOrbSO
  use Orbital_Spaces, only: nBas, nSym, nTot2
  use Constants, only: Zero, One, Two, Half
  class(WMK_Step_t), intent(inout) :: this
  real(kind=wp), intent(inout) :: CMO(*), OCC(*), P(*), FI(*), FA(*)
  real(kind=wp), intent(in) :: D(*), PA(*), D1A(*)
  real(kind=wp), intent(out) :: THMAX
  integer(kind=iwp), intent(in) :: IFINAL
  integer(kind=iwp) :: i, iInt, iMicro, iOffC, iOffG, iSym, k, n, nB, nInt, nPar, p_, q_
  integer(kind=iwp), allocatable :: Ip(:), Iq(:), Pp(:), Pq(:)
  real(kind=wp) :: dE, E2, E2Old, GNorm, Ratio, XMax
  real(kind=wp), allocatable :: At(:,:), C0(:), Dp(:), G(:,:), Pcur(:), Rm(:,:), Tm(:,:), Uint(:,:), Um(:,:), Wm(:,:), Xm(:,:)

  if ((IFINAL /= 0) .or. (.not. SO_Supported())) then
    call SXCTL(CMO,OCC,D,P,PA,FI,FA,D1A,THMAX,IFINAL)
    return
  end if

  ! the densities and orbitals of this macroiteration (before SXCTL,
  ! which reorders P)
  allocate(C0(nTot2),Dp(NACPAR),Pcur(NACPR2))
  C0(:) = CMO(1:nTot2)
  Dp(:) = D(1:NACPAR)
  Pcur(:) = P(1:NACPR2)
  call SXCTL(CMO,OCC,D,P,PA,FI,FA,D1A,THMAX,IFINAL)

  call SO_Dense_Setup(Dp,Pcur)
  call SO_Orbitals(C0)
  allocate(G(nOrbT,nOrbT),At(nOrbT,nOrbT),Rm(nOrbT,nOrbT),Um(nOrbT,nOrbT),Tm(nOrbT,nOrbT),Wm(nOrbT,nOrbT),Xm(nOrbT,nOrbT), &
           Uint(nOrbT,nOrbT))
  ! non-redundant rotations (all), and the internal ones (active-inactive)
  nPar = 0
  nInt = 0
  do p_=1,nOrbT
    do q_=1,p_-1
      if ((SymOf(p_) /= SymOf(q_)) .or. (Typ(p_) == Typ(q_)) .or. (Typ(p_)*Typ(q_) == 0)) cycle
      nPar = nPar+1
      if ((Typ(p_) == 2) .and. (Typ(q_) == 1)) nInt = nInt+1
    end do
  end do
  allocate(Pp(nPar),Pq(nPar),Ip(nInt),Iq(nInt))
  nPar = 0
  nInt = 0
  do p_=1,nOrbT
    do q_=1,p_-1
      if ((SymOf(p_) /= SymOf(q_)) .or. (Typ(p_) == Typ(q_)) .or. (Typ(p_)*Typ(q_) == 0)) cycle
      nPar = nPar+1
      Pp(nPar) = p_
      Pq(nPar) = q_
      if ((Typ(p_) == 2) .and. (Typ(q_) == 1)) then
        nInt = nInt+1
        Ip(nInt) = p_
        Iq(nInt) = q_
      end if
    end do
  end do

  ! 1. internal optimization with the exact energy
  Uint(:,:) = Ident()
  if (nInt > 0) then
    write(u6,'(1X,A)') 'WMK internal optimization:  iter      E              |g_int|'
    do iInt=1,this%Max_Internal
      Um(:,:) = Ident()
      call SO_Gradient_T(Um,G,At)
      GNorm = Zero
      do i=1,nInt
        GNorm = GNorm+G(Ip(i),Iq(i))**2
      end do
      GNorm = sqrt(GNorm)
      write(u6,'(1X,A,I8,F20.10,ES12.3)') 'WMK internal optimization:',iInt,SO_E2_Orbital(Um-Ident()),GNorm
      if (GNorm < 1.0e-6_wp) exit
      call AH_Solve(nInt,Ip,Iq,Um,At,G,this%Trust,Rm,XMax)
      call Expm(Rm,Xm)
      call SO_Rotate_Integrals(Xm)
      call DGEMM_('N','N',nOrbT,nOrbT,nOrbT,One,Uint,nOrbT,Xm,nOrbT,Zero,Wm,nOrbT)
      Uint(:,:) = Wm(:,:)
      Tm(:,:) = Zero
      call CI_Step(Tm)
    end do
  end if

  ! 2. micro-iterations on E^(2)(T)
  Um(:,:) = Ident()
  E2Old = SO_E2_Orbital(Um-Ident())
  ! trust region of the macroiteration: actual against predicted change
  if (this%Have_Prev) then
    Ratio = (E2Old-this%E_Prev)/(this%E_Pred-this%E_Prev)
    if (Ratio < 0.25_wp) then
      this%Trust_Tot = max(0.05_wp,Half*this%Trust_Tot)
    else if ((Ratio > 0.75_wp) .and. this%At_Boundary) then
      this%Trust_Tot = min(1.5_wp,1.5_wp*this%Trust_Tot)
    end if
    write(u6,'(1X,A,F10.4,A,F8.4)') 'WMK: actual/predicted energy change',Ratio,'  trust radius',this%Trust_Tot
  end if
  this%E_Prev = E2Old
  this%At_Boundary = .false.
  E2 = E2Old
  write(u6,'(1X,A)') 'WMK micro-iterations:  iter      E^(2)            dE          |g_orb|    max|dR|'
  do iMicro=1,this%Max_Micro
    call SO_Gradient_T(Um,G,At)
    GNorm = Zero
    do i=1,nPar
      GNorm = GNorm+G(Pp(i),Pq(i))**2
    end do
    GNorm = sqrt(GNorm)
    if ((GNorm < 1.0e-6_wp) .and. (iMicro > 1)) exit
    call AH_Solve(nPar,Pp,Pq,Um,At,G,this%Trust,Rm,XMax)
    if ((iMicro == 2) .and. SO_Check_Requested()) call FD_Check_T()
    ! U <- U exp(dR), with max|U - 1| <= Trust_Tot (bisection on dR)
    do k=1,30
      call Expm(Rm,Xm)
      call DGEMM_('N','N',nOrbT,nOrbT,nOrbT,One,Um,nOrbT,Xm,nOrbT,Zero,Wm,nOrbT)
      if (maxval(abs(Wm-Ident())) <= this%Trust_Tot) exit
      Rm(:,:) = Half*Rm(:,:)
      XMax = Half*XMax
      this%At_Boundary = .true.
    end do
    Um(:,:) = Wm(:,:)
    Tm(:,:) = Um(:,:)-Ident()
    call CI_Step(Tm)
    E2 = SO_E2_Orbital(Tm)
    dE = E2-E2Old
    E2Old = E2
    write(u6,'(1X,A,I8,F20.10,3ES12.3)') 'WMK micro-iterations:',iMicro,E2,dE,GNorm,XMax
    if ((GNorm < 1.0e-6_wp) .and. (abs(dE) < 1.0e-10_wp)) exit
    if (this%At_Boundary) exit
  end do
  this%E_Pred = E2
  this%Have_Prev = .true.

  ! new orbitals C0 Uint U, per irrep
  call DGEMM_('N','N',nOrbT,nOrbT,nOrbT,One,Uint,nOrbT,Um,nOrbT,Zero,Wm,nOrbT)
  CMO(1:nTot2) = C0(:)
  iOffC = 0
  iOffG = 0
  do iSym=1,nSym
    n = nOrbSO(iSym)
    nB = nBas(iSym)
    if (n > 0) call DGEMM_('N','N',nB,n,n,One,C0(iOffC+1),nB,Wm(iOffG+1:iOffG+n,iOffG+1:iOffG+n),n,Zero, &
                           CMO(iOffC+1),nB)
    iOffC = iOffC+nB**2
    iOffG = iOffG+n
  end do
  THMAX = maxval(abs(Wm-Ident()))
  call SO_Dense_Free()
  deallocate(C0,Dp,Pcur,G,At,Rm,Um,Tm,Wm,Xm,Uint,Pp,Pq,Ip,Iq)

contains

  function Ident() result(Id)
    real(kind=wp) :: Id(nOrbT,nOrbT)
    integer(kind=iwp) :: m
    Id(:,:) = Zero
    do m=1,nOrbT
      Id(m,m) = One
    end do
  end function Ident

  !> Y = exp(X) (Taylor)
  subroutine Expm(X,Y)
    real(kind=wp), intent(in) :: X(nOrbT,nOrbT)
    real(kind=wp), intent(out) :: Y(nOrbT,nOrbT)
    real(kind=wp), allocatable :: Term(:,:), Tmp(:,:)
    integer(kind=iwp) :: m
    allocate(Term(nOrbT,nOrbT),Tmp(nOrbT,nOrbT))
    Y(:,:) = Ident()
    Term(:,:) = Ident()
    do m=1,40
      call DGEMM_('N','N',nOrbT,nOrbT,nOrbT,One/real(m,kind=wp),Term,nOrbT,X,nOrbT,Zero,Tmp,nOrbT)
      Term(:,:) = Tmp(:,:)
      Y(:,:) = Y(:,:)+Term(:,:)
    end do
    deallocate(Term,Tmp)
  end subroutine Expm

  !> Augmented-Hessian step over the parameters (Lp(i),Lq(i)) at U, limited
  !> to the trust radius Trst (largest element); along the lowest
  !> eigenvector if its first component vanishes
  subroutine AH_Solve(nP,Lp,Lq,Uc,Atc,Gc,Trst,dR,XMx)
    integer(kind=iwp), intent(in) :: nP, Lp(nP), Lq(nP)
    real(kind=wp), intent(in) :: Uc(nOrbT,nOrbT), Atc(nOrbT,nOrbT), Gc(nOrbT,nOrbT), Trst
    real(kind=wp), intent(out) :: dR(nOrbT,nOrbT), XMx
    real(kind=wp), allocatable :: AH(:,:), Ev(:), HR(:,:), Work(:)
    real(kind=wp) :: Scal
    integer(kind=iwp) :: ii, jj, info, lWork
    allocate(AH(nP+1,nP+1),Ev(nP+1),HR(nOrbT,nOrbT))
    AH(:,:) = Zero
    do ii=1,nP
      AH(1,ii+1) = Gc(Lp(ii),Lq(ii))
      AH(ii+1,1) = Gc(Lp(ii),Lq(ii))
      dR(:,:) = Zero
      dR(Lp(ii),Lq(ii)) = One
      dR(Lq(ii),Lp(ii)) = -One
      call SO_HessVec_T(Uc,Atc,dR,HR)
      do jj=1,nP
        AH(jj+1,ii+1) = HR(Lp(jj),Lq(jj))
      end do
    end do
    AH(:,:) = Half*(AH(:,:)+transpose(AH(:,:)))
    lWork = max(1,3*(nP+1))
    allocate(Work(lWork))
    call DSYEV_('V','U',nP+1,AH,nP+1,Ev,Work,lWork,info)
    if (info /= 0) call Abend()
    XMx = Zero
    do ii=1,nP
      XMx = max(XMx,abs(AH(ii+1,1)))
    end do
    if (abs(AH(1,1)) > 1.0e-12_wp*XMx) then
      Scal = One/AH(1,1)
      XMx = XMx*abs(Scal)
      if (XMx > Trst) then
        Scal = Scal*Trst/XMx
        XMx = Trst
      end if
    else
      Scal = Trst/XMx
      if (dot_product(AH(1,2:nP+1),AH(2:nP+1,1)) > Zero) Scal = -Scal
      XMx = Trst
    end if
    dR(:,:) = Zero
    do ii=1,nP
      dR(Lp(ii),Lq(ii)) = Scal*AH(ii+1,1)
      dR(Lq(ii),Lp(ii)) = -dR(Lp(ii),Lq(ii))
    end do
    deallocate(AH,Ev,HR,Work)
  end subroutine AH_Solve

  !> CI step with H^(2)(T) through the solver interface; new averaged densities
  subroutine CI_Step(Tc)
    real(kind=wp), intent(in) :: Tc(nOrbT,nOrbT)
    real(kind=wp), allocatable :: h1(:), g2(:), Energy(:), Dtmp(:), DStmp(:), Ptmp(:), PAtmp(:)
    real(kind=wp) :: Ec2, Wgt
    integer(kind=iwp) :: jRoot, kRoot
    type(AS_Problem_t) :: P2
    type(AS_Info_t) :: CI_Info
    allocate(h1(NACPAR),g2(NACPR2),Energy(lRoots),Dtmp(NAC**2),DStmp(NAC**2),Ptmp(NACPR2),PAtmp(NACPR2))
    call SO_Pack_H2(Tc,NACTEL,h1,g2,Ec2)
    P2 = Problem
    P2%h1 = h1
    P2%g2 = g2
    P2%E_Core = Ec2
    P2%Restart = .true.
    call Solver%solve(P2,Energy,CI_Info)
    Dp(:) = Zero
    Pcur(:) = Zero
    do jRoot=1,lRoots
      Wgt = Zero
      do kRoot=nRoots,1,-1
        if (iRoot(kRoot) == jRoot) then
          Wgt = Weight(kRoot)
          exit
        end if
      end do
      if (Wgt == Zero) cycle
      call Solver_State_RDMs(jRoot,Dtmp,DStmp,Ptmp,PAtmp)
      Dp(:) = Dp(:)+Wgt*Dtmp(1:NACPAR)
      Pcur(:) = Pcur(:)+Wgt*Ptmp(1:NACPR2)
    end do
    call SO_Set_Densities(Dp,Pcur)
    deallocate(h1,g2,Energy,Dtmp,DStmp,Ptmp,PAtmp)
  end subroutine CI_Step

  !> Gradient and Hessian at U (not 1) against finite differences of
  !> E^(2)(U exp(eps dR) - 1), fixed densities
  subroutine FD_Check_T()
    real(kind=wp) :: Ep, Em, E0, Eps, gv, vHv
    real(kind=wp), allocatable :: Up(:,:), HR(:,:)
    allocate(Up(nOrbT,nOrbT),HR(nOrbT,nOrbT))
    Eps = 1.0e-4_wp
    E0 = SO_E2_Orbital(Um-Ident())
    call Expm(Eps*Rm,Xm)
    call DGEMM_('N','N',nOrbT,nOrbT,nOrbT,One,Um,nOrbT,Xm,nOrbT,Zero,Up,nOrbT)
    Ep = SO_E2_Orbital(Up-Ident())
    call Expm(-Eps*Rm,Xm)
    call DGEMM_('N','N',nOrbT,nOrbT,nOrbT,One,Um,nOrbT,Xm,nOrbT,Zero,Up,nOrbT)
    Em = SO_E2_Orbital(Up-Ident())
    call SO_HessVec_T(Um,At,Rm,HR)
    gv = Zero
    vHv = Zero
    do i=1,nPar
      gv = gv+Rm(Pp(i),Pq(i))*G(Pp(i),Pq(i))
      vHv = vHv+Rm(Pp(i),Pq(i))*HR(Pp(i),Pq(i))
    end do
    write(u6,'(1X,A,2ES16.8,A,2ES16.8)') 'WMK FD check at U: g.v anal/FD',gv,(Ep-Em)/(Two*Eps),'  v.H.v anal/FD',vHv, &
                                         (Ep+Em-Two*E0)/Eps**2
    deallocate(Up,HR)
  end subroutine FD_Check_T

end subroutine WMK_Step

function WMK_Label(this) result(Label)
  class(WMK_Step_t), intent(in) :: this
  character(len=16) :: Label
  Label = 'WMK (dense)'
  if (this%Trust < 0.0_wp) Label = ''
end function WMK_Label

end module SO_WMK_Step
