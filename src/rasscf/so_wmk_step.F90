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

!> Hybrid start: super-CI steps until max|BLB| (largest Brillouin element of
!> the super-CI step) is below this value, then second-order steps. The
!> super-CI path then selects the solution as in the two-step optimizer
!> (with second-order steps from the start WMK often reached other local
!> minima than the RASSCF test references); see OPTImizer in rasscf.rst.
real(kind=wp), parameter :: Switch_BLB_Default = 1.0e-2_wp
!> Active-space guard (default; the user's choice: stay in the active space of
!> the starting orbitals, as super-CI does, also where that is a saddle point).
!> SXCTL computes a super-CI step in every second-order iteration as well; the
!> disagreement d = Act_Deficit(super-CI orbitals, second-order orbitals) of an
!> iteration falls quadratically to zero when both head for the same solution,
!> and stalls or grows when the second-order steps follow a direction super-CI
!> does not see (negative curvature, orbital-CI coupling: another minimum
!> outside the active space). From the second second-order step on, the step is
!> rejected when d > max(Disagree_Floor, Disagree_Factor * d_previous): the
!> orbitals at the switch are restored (a point on the super-CI path) and
!> super-CI steps are taken for the rest of the run. Values from the timing set
!> and the RASSCF tests (2026-11-27): runs ending on the super-CI solution have
!> d falling by 10-100 per step (e.g. 1.4, 0.12, 1.6e-3, 3e-7); runs that leave
!> the active space stall or grow (0.17, 1.9e-3, 0.12; 0.043, 0.24; 0.64, 0.60).
!> MOLCAS_SO_FREE=YES (development) switches the guard off: second order to
!> the true minimum.
!> Disagree_Floor: below it d is converged noise (normal runs reach 1e-8 and less
!> within 2-3 steps; tests 104/398 sit at 1e-5 near convergence), so it never
!> trips the guard. Disagree_Factor: normal runs reduce d by 10-100 per step,
!> the smallest reduction seen in a normal run was 12 (n2 cc-pVTZ r = 0.549),
!> runs leaving the active space reduce it by less than 2 or let it grow.
real(kind=wp), parameter :: Disagree_Floor = 1.0e-4_wp, Disagree_Factor = 0.5_wp

!> development printout of the second-order steps (RASSCF print level
!> IPRLOC(4) >= DEBUG; set in WMK_Init); the normal output is the
!> iteration table of RASSCF and WMK_Print_Settings
logical(kind=iwp) :: Dbg_Print = .false.

type, extends(Orbital_Step_t) :: WMK_Step_t
  real(kind=wp) :: Trust = 0.3_wp             !< largest element of one micro step dR
  real(kind=wp) :: Trust_Tot = 0.5_wp         !< largest element of T = U - 1 in a macroiteration
  real(kind=wp) :: Switch_BLB = Switch_BLB_Default  !< switch threshold on max|BLB| (hybrid start)
  real(kind=wp) :: Last_BLB = huge(1.0_wp)    !< max|BLB| of the last super-CI step
  !> .true. once switched to second-order steps; stays so for the rest of this
  !> RASSCF run (the step object is created anew by Optimize in each run, so
  !> every geometry or new RASSCF run starts with super-CI steps again)
  logical(kind=iwp) :: Switched = .false.
  !> the orbitals this RASSCF run started from (first call), for the
  !> active-space deficit printed after every step (Act_Deficit)
  real(kind=wp), allocatable :: CMO_Start(:)
  real(kind=wp), allocatable :: CMO_Switch(:)  !< the orbitals at the switch (guard reference)
  !> the super-CI orbitals SXCTL computed in this second-order iteration (for the
  !> deficit between the super-CI and the second-order step; development)
  real(kind=wp), allocatable :: CMO_SX(:)
  real(kind=wp) :: Disagree_Prev = huge(1.0_wp)  !< disagreement d of the previous second-order step (guard)
  integer(kind=iwp) :: nSO_Steps = 0           !< second-order steps taken since the switch
  logical(kind=iwp) :: Guard = .true.          !< active-space guard on (.false.: true minimum)
  logical(kind=iwp) :: Locked = .false.        !< guard tripped: super-CI for the rest of the run
  logical(kind=iwp) :: Have_Solver_State = .false.  !< the CI solver saved its state at the switch
  logical(kind=iwp) :: Restored_Now = .false.  !< this iteration restored the switch (or start) orbitals
  real(kind=wp) :: E_Prev = 0.0_wp, E_Pred = 0.0_wp  !< energy and predicted E^(2) of the previous macroiteration
  logical(kind=iwp) :: Have_Prev = .false., At_Boundary = .false., Initialized = .false.
  integer(kind=iwp) :: Max_Micro = 30, Max_Internal = 10
contains
  procedure :: step => WMK_Step
  procedure :: label => WMK_Label
  procedure :: restored => WMK_Restored
end type WMK_Step_t

public :: SO_WMK_Requested, WMK_Print_Settings, WMK_Step_t

contains

function SO_WMK_Requested() result(Res)
  logical(kind=iwp) :: Res
  character(len=8) :: Val
  integer(kind=iwp) :: Length, iStat
  call get_environment_variable('MOLCAS_SO_STEP',Val,Length,iStat)
  Res = (iStat == 0) .and. ((Val(1:3) == 'WMK') .or. (Val(1:3) == 'wmk'))
end function SO_WMK_Requested

!> The orbital step of OPTImizer = SECOnd: super-CI (SXCTL) in the final
!> iteration, for unsupported cases (SO_Supported) and before the switch
!> (hybrid start, Switch_BLB_Default); second-order steps (WMK_Second_Order)
!> otherwise. Arguments as for SXCTL.
subroutine WMK_Step(this,CMO,OCC,D,P,PA,FI,FA,D1A,THMAX,IFINAL)
  use SO_Dense, only: SO_Supported
  use rasscf_global, only: CBLBM
  use RAS_Solver, only: Solver_Restore_State, Solver_Save_State
  use Active_Space_Check, only: Act_Deficit
  use Orbital_Spaces, only: nSym, nTot2
  use stdalloc, only: mma_allocate, mma_deallocate
  use Constants, only: Zero, One
  class(WMK_Step_t),intent(inout) :: this
  real(kind=wp), intent(inout) :: CMO(*), OCC(*), P(*), FI(*), FA(*)
  real(kind=wp), intent(in) :: D(*), PA(*), D1A(*)
  real(kind=wp), intent(out) :: THMAX
  integer(kind=iwp), intent(in) :: IFINAL
  integer(kind=iwp) :: iRc
  real(kind=wp) :: Def, Def_Irr(8), Def_Irr_Sw(8), Def_Sw, Def_SX

  this%Restored_Now = .false.
  if (.not. this%Initialized) then
    call WMK_Init(this)
    call mma_allocate(this%CMO_Start,nTot2,Label='WMK_CMO0')
    this%CMO_Start(:) = CMO(1:nTot2)
  end if
  ! the switch is decided on the gradient of the previous super-CI step
  if ((.not. this%Switched) .and. (.not. this%Locked) .and. (this%Last_BLB < this%Switch_BLB)) then
    this%Switched = .true.
    call mma_allocate(this%CMO_Switch,nTot2,Label='WMK_CMOS')
    this%CMO_Switch(:) = CMO(1:nTot2)
    ! the CI state that belongs to these orbitals (for a rejection)
    this%Have_Solver_State = Solver_Save_State()
    if (Dbg_Print) write(u6,'(1X,A,ES10.2,A)') 'WMK: max|BLB| below',this%Switch_BLB,': second-order steps from here'
  end if
  Def_Sw = Zero
  if ((IFINAL /= 0) .or. (.not. this%Switched) .or. (.not. SO_Supported())) then
    call SXCTL(CMO,OCC,D,P,PA,FI,FA,D1A,THMAX,IFINAL)
    this%Last_BLB = abs(CBLBM)
  else
    call WMK_Second_Order(this,CMO,OCC,D,P,PA,FI,FA,D1A,THMAX,IFINAL)
    ! active-space guard: deficit against the orbitals at the switch
    call Act_Deficit(nTot2,this%CMO_Switch,CMO(1:nTot2),Def_Sw,Def_Irr_Sw,iRc)
    ! active-space guard: disagreement between the second-order and the super-CI step
    call Act_Deficit(nTot2,this%CMO_SX,CMO(1:nTot2),Def_SX,Def_Irr_Sw,iRc)
    this%nSO_Steps = this%nSO_Steps+1
    if (Dbg_Print) write(u6,'(1X,A,ES11.3)') 'WMK: active-space deficit second-order vs super-CI step',Def_SX
    if (iRc /= 0) write(u6,'(6X,A)') 'No AO overlap on ONEINT: the active-space guard of the second-order steps is not applied'
    if ((iRc == 0) .and. this%Guard .and. (this%nSO_Steps > 1) .and. &
        (Def_SX > max(Disagree_Floor,Disagree_Factor*this%Disagree_Prev))) then
      ! reject: back to the orbitals at the switch, which lie on the super-CI
      ! path (from the orbitals of this iteration super-CI may slide to the
      ! other minimum); ROTMAX of the rejected step stays, so RASSCF does
      ! not take this iteration for convergence
      if (Dbg_Print) write(u6,'(1X,A,ES10.3,A,ES10.3,A)') 'WMK: step rejected, second-order and super-CI steps disagree (', &
        Def_SX,' after',this%Disagree_Prev,'); back to the switch (orbitals and CI), super-CI from here'
      write(u6,'(6X,A)') 'Second-order step rejected (it leaves the starting active space); super-CI steps from here'
      ! with the CI state of the switch, so that super-CI continues on its own
      ! path (orbitals alone were not enough: super-CI then still slid to the
      ! other solution, h2o cc-pVDZ C1, test 803); a solver that cannot
      ! restore its state: back to the starting orbitals instead
      if (this%Have_Solver_State) this%Have_Solver_State = Solver_Restore_State()
      if (this%Have_Solver_State) then
        CMO(1:nTot2) = this%CMO_Switch(:)
      else
        write(u6,'(6X,A)') 'The CI solver cannot restore its state: back to the starting orbitals'
        CMO(1:nTot2) = this%CMO_Start(:)
      end if
      THMAX = Zero
      this%Restored_Now = .true.
      this%Switched = .false.
      this%Locked = .true.
      call mma_deallocate(this%CMO_Switch)
    end if
    this%Disagree_Prev = Def_SX
  end if
  ! how far the active space has moved from the start and from the switch (0: not at all)
  if (allocated(this%CMO_Start)) then
    call Act_Deficit(nTot2,this%CMO_Start,CMO(1:nTot2),Def,Def_Irr,iRc)
    if ((iRc == 0) .and. Dbg_Print) write(u6,'(1X,A,F10.6,A,F10.6,A,8F9.5)') 'WMK: active-space deficit vs start',Def, &
      '  vs switch',Def_Sw,'  per irrep vs start',Def_Irr(1:nSym)
    if (IFINAL /= 0) then
      ! for the verification tests: the number of rejected second-order steps
      ! (0 or 1: after a rejection the run is Locked to super-CI)
      call Add_Info('WMK_REJECT',[merge(One,Zero,this%Locked)],1,8)
      call mma_deallocate(this%CMO_Start)
      call mma_deallocate(this%CMO_Switch,safe='*')
      call mma_deallocate(this%CMO_SX,safe='*')
    end if
  end if
end subroutine WMK_Step

!> The settings of the second-order optimizer for the optimization
!> specifications of RASSCF (InpPri): left = indentation of that section.
!> The development switches (WMK_Init) are applied to a local object.
subroutine WMK_Print_Settings(left)
  use SO_Dense, only: SO_Supported
  integer(kind=iwp), intent(in) :: left
  type(WMK_Step_t) :: Tmp
  character(len=40) :: Why
  character(len=24) :: FA, FR
  write(FA,'(A,I3.3,A)') '(',left,'X,A)'
  write(FR,'(A,I3.3,A)') '(',left,'X,A,T45,ES10.3)'
  call WMK_Init(Tmp)
  write(u6,FA) 'Optimizer: second order (Werner-Meyer-Knowles, uncoupled)'
  write(u6,FR) '  super-CI steps while max BLB >',Tmp%Switch_BLB
  write(u6,FR) '  trust radius of a micro step',Tmp%Trust
  write(u6,FR) '  trust radius of a macro iteration',Tmp%Trust_Tot
  if (Tmp%Guard) then
    write(u6,FA) '  stays in the active space of the starting orbitals'
  else
    write(u6,FA) '  active-space guard off: may leave the starting active space'
  end if
  if (.not. SO_Supported(Why)) write(u6,FA) '  not covered by the second-order model ('//trim(Why)//'): super-CI steps only'
end subroutine WMK_Print_Settings

!> Development: MOLCAS_SO_FREE=YES (no active-space guard),
!> MOLCAS_SO_SWITCH=<max|BLB|> (0: no super-CI start),
!> MOLCAS_SO_TRUST="<micro step> <macro iteration>" (max elements)
subroutine WMK_Init(this)
  use output_ras, only: IPRLOC
  use PrintLevel, only: DEBUG
  class(WMK_Step_t),intent(inout) :: this
  character(len=64) :: Val
  integer(kind=iwp) :: Length, iStat, iErr
  real(kind=wp) :: T1, T2
  this%Initialized = .true.
  Dbg_Print = (IPRLOC(4) >= DEBUG)
  call get_environment_variable('MOLCAS_SO_FREE',Val,Length,iStat)
  if ((iStat == 0) .and. ((Val(1:1) == 'Y') .or. (Val(1:1) == 'y'))) then
    this%Guard = .false.
    if (Dbg_Print) write(u6,'(1X,A)') 'WMK: active-space guard off (MOLCAS_SO_FREE): second order to the true minimum'
  end if
  call get_environment_variable('MOLCAS_SO_SWITCH',Val,Length,iStat)
  if (iStat == 0) then
    read(Val,*,iostat=iErr) T1
    if (iErr == 0) then
      this%Switch_BLB = T1
      if (Dbg_Print) write(u6,'(1X,A,ES10.2)') 'WMK: switch to second order at max|BLB| (MOLCAS_SO_SWITCH):',T1
    end if
  end if
  call get_environment_variable('MOLCAS_SO_TRUST',Val,Length,iStat)
  if (iStat /= 0) return
  read(Val,*,iostat=iErr) T1,T2
  if (iErr /= 0) return
  this%Trust = T1
  this%Trust_Tot = T2
  if (Dbg_Print) write(u6,'(1X,A,2F8.4)') 'WMK: trust radii (micro step, macro iteration) from MOLCAS_SO_TRUST:',T1,T2
end subroutine WMK_Init

!> One second-order orbital step (see the module header); SXCTL is still
!> called first for the bookkeeping of the iteration. Arguments as for
!> SXCTL: CMO (in/out) orbitals, nBas x nBas per irrep; OCC (in/out)
!> occupation numbers; D (in) active 1-RDM, packed, symmetry-blocked
!> (DBLOCK); P, PA (in/out, in) 2-RDMs, packed (PMAT_RASSCF); FI, FA
!> (in/out) inactive and active Fock matrices, triangular per irrep;
!> D1A (in) active density, AO basis; THMAX (out) largest element of
!> U - 1; IFINAL (in) /= 0 in the final iteration.
subroutine WMK_Second_Order(this,CMO,OCC,D,P,PA,FI,FA,D1A,THMAX,IFINAL)
  use SO_Dense, only: nOrbT, SO_Dense_Free, SO_Dense_Setup, SO_E2_Orbital, SO_Gradient_T, SO_Hess_Diag, SO_HessVec_T, &
                      SO_Orbitals, SO_Pack_H2, SO_Rotate_Integrals, SO_Set_Densities, SO_SymGemm, SymOf, Typ
  use SO_Check_Mod, only: SO_Check_Requested
  use AS_Solver, only: AS_Info_t, AS_Problem_t
  use RAS_Solver, only: Problem, Solver, Solver_State_RDMs
  use rasscf_global, only: iRoot, ITERSX, lRoots, NAC, NACPAR, NACPR2, nRoots, QNSTEP, QNUPDT, ROTMAX, TMIN, Weight
  use CI_Input, only: NACTEL
  use SO_Integrals, only: nOrbSO
  use Orbital_Spaces, only: nBas, nSym, nTot, nTot1, nTot2
  use Constants, only: Zero, One, Two, Half
  use stdalloc, only: mma_allocate
  class(WMK_Step_t),intent(inout) :: this
  real(kind=wp), intent(inout) :: CMO(nTot2), OCC(nTot), P(NACPR2), FI(nTot1), FA(nTot1)
  real(kind=wp), intent(in) :: D(NACPAR), PA(NACPR2), D1A(nTot2)
  real(kind=wp), intent(out) :: THMAX
  integer(kind=iwp), intent(in) :: IFINAL
  integer(kind=iwp) :: i, iInt, iMicro, iOffC, iOffG, iSym, k, n, nB, nInt, nPar, p_, q_
  integer(kind=iwp), allocatable :: Ip(:), Iq(:), Pp(:), Pq(:)
  real(kind=wp) :: dE, E2, E2Old, GNorm, GThr, Ratio, XMax
  integer(kind=iwp) :: Loc2(2)
  real(kind=wp), allocatable :: At(:,:), C0(:), Dp(:), G(:,:), Pcur(:), Rm(:,:), Tm(:,:), Uint(:,:), Um(:,:), Wm(:,:), Xm(:,:)
  ! development timers: SXCTL, integrals, AH, CI step (H2 + solver), E2/gradient
  real(kind=wp) :: Tim(8), T0

  ! the densities and orbitals of this macroiteration (before SXCTL,
  ! which reorders P)
  allocate(C0(nTot2),Dp(NACPAR),Pcur(NACPR2))
  C0(:) = CMO(1:nTot2)
  Dp(:) = D(1:NACPAR)
  Pcur(:) = P(1:NACPR2)
  Tim(:) = Zero
  call cpu_time(T0)
  call SXCTL(CMO,OCC,D,P,PA,FI,FA,D1A,THMAX,IFINAL)
  call Tick(1)
  if (.not. allocated(this%CMO_SX)) call mma_allocate(this%CMO_SX,nTot2,Label='WMK_CMOX')
  this%CMO_SX(:) = CMO(1:nTot2)

  call SO_Dense_Setup(Dp,Pcur)
  call SO_Orbitals(C0)
  call Tick(2)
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
    if (Dbg_Print) write(u6,'(1X,A)') 'WMK internal optimization:  iter      E              |g_int|'
    do iInt=1,this%Max_Internal
      Um(:,:) = Ident()
      call SO_Gradient_T(Um,G,At)
      GNorm = Zero
      do i=1,nInt
        GNorm = GNorm+G(Ip(i),Iq(i))**2
      end do
      GNorm = sqrt(GNorm)
      if (Dbg_Print) write(u6,'(1X,A,I8,F20.10,ES12.3)') 'WMK internal optimization:',iInt,SO_E2_Orbital(Um-Ident()),GNorm
      if (GNorm < 1.0e-6_wp) exit
      call Tick(5)
      call AH_Solve(nInt,Ip,Iq,Um,At,G,this%Trust,Rm,XMax)
      call Tick(3)
      call Expm(Rm,Xm)
      call SO_Rotate_Integrals(Xm)
      call SO_SymGemm('BB','N','N',One,Uint,Xm,Zero,Wm)
      Uint(:,:) = Wm(:,:)
      Tm(:,:) = Zero
      call Tick(5)
      call CI_Step(Tm)
      call Tick(4)
    end do
  end if

  ! 2. micro-iterations on E^(2)(T)
  Um(:,:) = Ident()
  E2Old = SO_E2_Orbital(Um-Ident())
  ! trust region of the macroiteration: actual against predicted change
  if (this%Have_Prev) then
    ! a vanishing predicted change carries no information (0/0): keep the radius
    if (abs(this%E_Pred-this%E_Prev) > 1.0e-10_wp) then
      Ratio = (E2Old-this%E_Prev)/(this%E_Pred-this%E_Prev)
    else
      Ratio = Half
    end if
    if (Ratio < 0.25_wp) then
      this%Trust_Tot = max(0.05_wp,Half*this%Trust_Tot)
    else if ((Ratio > 0.75_wp) .and. this%At_Boundary) then
      this%Trust_Tot = min(1.5_wp,1.5_wp*this%Trust_Tot)
    end if
    if (Dbg_Print) write(u6,'(1X,A,F10.4,A,F8.4)') 'WMK: actual/predicted energy change',Ratio,'  trust radius',this%Trust_Tot
  end if
  this%E_Prev = E2Old
  this%At_Boundary = .false.
  E2 = E2Old
  if (Dbg_Print) write(u6,'(1X,A)') 'WMK micro-iterations:  iter      E^(2)            dE          |g_orb|    max|dR|'
  do iMicro=1,this%Max_Micro
    call SO_Gradient_T(Um,G,At)
    GNorm = Zero
    do i=1,nPar
      GNorm = GNorm+G(Pp(i),Pq(i))**2
    end do
    GNorm = sqrt(GNorm)
    ! solve the micro problem to 1e-2 of the initial gradient (at most
    ! 1e-6): a fixed absolute threshold makes the orbital-CI coupling
    ! converge only linearly near convergence
    if (iMicro == 1) GThr = max(1.0e-12_wp,min(1.0e-6_wp,1.0e-2_wp*GNorm))
    if ((GNorm < GThr) .and. (iMicro > 1)) exit
    call Tick(5)
    call AH_Solve(nPar,Pp,Pq,Um,At,G,this%Trust,Rm,XMax)
    call Tick(3)
    if ((iMicro == 2) .and. SO_Check_Requested()) call FD_Check_T()
    ! U <- U exp(dR), with max|U - 1| <= Trust_Tot (bisection on dR)
    do k=1,30
      call Expm(Rm,Xm)
      call SO_SymGemm('BB','N','N',One,Um,Xm,Zero,Wm)
      if (maxval(abs(Wm-Ident())) <= this%Trust_Tot) exit
      Rm(:,:) = Half*Rm(:,:)
      XMax = Half*XMax
      this%At_Boundary = .true.
    end do
    Um(:,:) = Wm(:,:)
    Tm(:,:) = Um(:,:)-Ident()
    call Tick(5)
    call CI_Step(Tm)
    call Tick(4)
    E2 = SO_E2_Orbital(Tm)
    dE = E2-E2Old
    E2Old = E2
    if (Dbg_Print) write(u6,'(1X,A,I8,F20.10,3ES12.3)') 'WMK micro-iterations:',iMicro,E2,dE,GNorm,XMax
    if ((GNorm < GThr) .and. (abs(dE) < 1.0e-12_wp)) exit
    if (this%At_Boundary) exit
  end do
  this%E_Pred = E2
  this%Have_Prev = .true.
  ! the iteration table of RASSCF (set by SXCTL for its super-CI step):
  ! step type SO, the micro-iterations in the SX column, no QN, no line search
  ITERSX = min(iMicro,this%Max_Micro)
  QNSTEP = 'SO'
  QNUPDT = ' NO'
  TMIN = Zero
  call Tick(5)
  if (Dbg_Print) write(u6,'(1X,A,5F9.2,A,3F9.2)') 'WMK timing (s): SXCTL, integrals, AH, CI step, E2/grad:',Tim(1:5), &
    '  CI step = H2, solver, RDMs:',Tim(6:8)

  ! new orbitals C0 Uint U, per irrep
  call SO_SymGemm('BB','N','N',One,Uint,Um,Zero,Wm)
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
  ! the convergence test of RASSCF uses ROTMAX (set by SXCTL for the
  ! super-CI step it computed): replace it by the largest element of
  ! the step taken
  Xm(:,:) = Wm(:,:)-Ident()
  Loc2(:) = maxloc(abs(Xm))
  ROTMAX = Xm(Loc2(1),Loc2(2))
  call SO_Dense_Free()
  deallocate(C0,Dp,Pcur,G,At,Rm,Um,Tm,Wm,Xm,Uint,Pp,Pq,Ip,Iq)

contains

  subroutine Tick(iT)
    integer(kind=iwp), intent(in) :: iT
    real(kind=wp) :: T1
    call cpu_time(T1)
    Tim(iT) = Tim(iT)+T1-T0
    T0 = T1
  end subroutine Tick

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
      call SO_SymGemm('BB','N','N',One/real(m,kind=wp),Term,X,Zero,Tmp)
      Term(:,:) = Tmp(:,:)
      Y(:,:) = Y(:,:)+Term(:,:)
    end do
    deallocate(Term,Tmp)
  end subroutine Expm

  !> AH step: Davidson (default) or the explicit Hessian (MOLCAS_SO_AH=DENSE);
  !> with MOLCAS_SO_CHECK=YES both, compared
  subroutine AH_Solve(nP,Lp,Lq,Uc,Atc,Gc,Trst,dR,XMx)
    integer(kind=iwp), intent(in) :: nP, Lp(nP), Lq(nP)
    real(kind=wp), intent(in) :: Uc(nOrbT,nOrbT), Atc(nOrbT,nOrbT), Gc(nOrbT,nOrbT), Trst
    real(kind=wp), intent(out) :: dR(nOrbT,nOrbT), XMx
    real(kind=wp), allocatable :: dR2(:,:), Hd(:), HRc(:,:)
    real(kind=wp) :: DMx, XMx2
    integer(kind=iwp) :: m
    character(len=8) :: Val
    integer(kind=iwp) :: Length, iStat
    call get_environment_variable('MOLCAS_SO_AH',Val,Length,iStat)
    if ((iStat == 0) .and. ((Val(1:1) == 'D') .or. (Val(1:1) == 'd'))) then
      call AH_Solve_Dense(nP,Lp,Lq,Uc,Atc,Gc,Trst,dR,XMx)
      return
    end if
    call AH_Davidson(nOrbT,nP,Lp,Lq,Uc,Atc,Gc,Trst,dR,XMx)
    if (SO_Check_Requested()) then
      allocate(dR2(nOrbT,nOrbT))
      call AH_Solve_Dense(nP,Lp,Lq,Uc,Atc,Gc,Trst,dR2,XMx2)
      write(u6,'(1X,A,2ES12.4,A,ES12.4)') 'WMK AH check: max|dR| Davidson/dense',XMx,XMx2,'  max|diff|',maxval(abs(dR-dR2))
      ! exact Hessian diagonal at U = 1 against unit-vector products (at the current U)
      allocate(Hd(nP),HRc(nOrbT,nOrbT))
      call SO_Hess_Diag(nP,Lp,Lq,Hd)
      DMx = Zero
      do m=1,nP
        dR2(:,:) = Zero
        dR2(Lp(m),Lq(m)) = One
        dR2(Lq(m),Lp(m)) = -One
        call SO_HessVec_T(Uc,Atc,dR2,HRc)
        DMx = max(DMx,abs(HRc(Lp(m),Lq(m))-Hd(m)))
      end do
      write(u6,'(1X,A,ES12.4,A,ES12.4)') 'WMK AH check: max|Hdiag(U=1) - H(U)_ii|',DMx,'  max|U-1|',maxval(abs(Uc-Ident()))
      deallocate(Hd,HRc)
      deallocate(dR2)
    end if
  end subroutine AH_Solve

  !> Augmented-Hessian step over the parameters (Lp(i),Lq(i)) at U, limited
  !> to the trust radius Trst (largest element); along the lowest
  !> eigenvector if its first component vanishes
  subroutine AH_Solve_Dense(nP,Lp,Lq,Uc,Atc,Gc,Trst,dR,XMx)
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
  end subroutine AH_Solve_Dense

  !> CI step with H^(2)(T) through the solver interface; new averaged densities
  subroutine CI_Step(Tc)
    real(kind=wp), intent(in) :: Tc(nOrbT,nOrbT)
    real(kind=wp), allocatable :: h1(:), g2(:), Energy(:), Dtmp(:), DStmp(:), Ptmp(:), PAtmp(:)
    real(kind=wp) :: Ec2, Wgt
    integer(kind=iwp) :: jRoot, kRoot
    type(AS_Problem_t) :: P2
    type(AS_Info_t) :: CI_Info
    allocate(h1(NACPAR),g2(NACPR2),Energy(lRoots),Dtmp(NAC**2),DStmp(NAC**2),Ptmp(NACPR2),PAtmp(NACPR2))
    call Tick(4)
    call SO_Pack_H2(Tc,NACTEL,h1,g2,Ec2)
    call Tick(6)
    P2 = Problem
    P2%h1 = h1
    P2%g2 = g2
    P2%E_Core = Ec2
    P2%Restart = .true.
    call Solver%solve(P2,Energy,CI_Info)
    call Tick(7)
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
    call Tick(8)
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

end subroutine WMK_Second_Order

!> Davidson solution of the damped AH problem (KKW-I Eq. 33)
!>   ( 0      lam g^T ) ( v0 )       ( v0 )
!>   ( lam g  H       ) ( v  ) = mu  ( v  ),   x = v / (lam v0),
!> i.e. g + (H - mu) x = 0, with lam >= 1 chosen by bisection (in the
!> subspace) so that max|x| <= Trst; Hessian-vector products only,
!> diagonal preconditioner (exact Hessian diagonal at U = 1)
subroutine AH_Davidson(nOrbT,nP,Lp,Lq,Uc,Atc,Gc,Trst,dR,XMx)
  use SO_Dense, only: SO_Hess_Diag, SO_HessVec_T
  use Constants, only: Zero, One, Two, Half
  integer(kind=iwp), intent(in) :: nOrbT
  integer(kind=iwp), intent(in) :: nP, Lp(nP), Lq(nP)
  real(kind=wp), intent(in) :: Uc(nOrbT,nOrbT), Atc(nOrbT,nOrbT), Gc(nOrbT,nOrbT), Trst
  real(kind=wp), intent(out) :: dR(nOrbT,nOrbT), XMx
  integer(kind=iwp), parameter :: MaxSub = 40
  real(kind=wp), allocatable :: Bv(:,:), Sv(:,:), gv(:), Hd(:), x(:), r(:), HR(:,:), Rv(:,:), c(:)
  real(kind=wp) :: Gnrm, Lam, Lo, Hi, Mu, RNrm, Tol, Den, v0
  integer(kind=iwp) :: ii, jj, iIt, nB, iBis
  allocate(Bv(nP,MaxSub),Sv(nP,MaxSub),gv(nP),Hd(nP),x(nP),r(nP),HR(nOrbT,nOrbT),Rv(nOrbT,nOrbT),c(MaxSub))
  do ii=1,nP
    gv(ii) = Gc(Lp(ii),Lq(ii))
  end do
  call SO_Hess_Diag(nP,Lp,Lq,Hd)
  Gnrm = sqrt(dot_product(gv,gv))
  dR(:,:) = Zero
  XMx = Zero
  if (Gnrm < 1.0e-14_wp) then
    deallocate(Bv,Sv,gv,Hd,x,r,HR,Rv,c)
    return
  end if
  Tol = max(1.0e-2_wp*Gnrm,1.0e-10_wp)
  ! first vector: preconditioned gradient
  do ii=1,nP
    Bv(ii,1) = -gv(ii)/max(abs(Hd(ii)),1.0e-2_wp)
  end do
  Bv(:,1) = Bv(:,1)/sqrt(dot_product(Bv(:,1),Bv(:,1)))
  nB = 0
  Lam = One
  do iIt=1,MaxSub
    nB = nB+1
    call HVec(Bv(:,nB),Sv(:,nB))
    ! damping: lam = 1, or bisection so that max|x| = Trst
    call Sub_Solve(One,x,Mu,c)
    Lam = One
    if (maxval(abs(x)) > Trst) then
      Lo = One
      Hi = Two
      do iBis=1,60
        call Sub_Solve(Hi,x,Mu,c)
        if (maxval(abs(x)) <= Trst) exit
        Lo = Hi
        Hi = Two*Hi
      end do
      do iBis=1,50
        Lam = Half*(Lo+Hi)
        call Sub_Solve(Lam,x,Mu,c)
        if (maxval(abs(x)) > Trst) then
          Lo = Lam
        else
          Hi = Lam
        end if
        if (Hi-Lo < 1.0e-6_wp*Lo) exit
      end do
      Lam = Hi
      call Sub_Solve(Lam,x,Mu,c)
    end if
    ! residual of g + (H - mu) x = 0
    r(:) = gv(:)-Mu*x(:)
    do jj=1,nB
      r(:) = r(:)+(c(jj))*Sv(:,jj)
    end do
    RNrm = sqrt(dot_product(r,r))
    if ((RNrm < Tol) .or. (nB == min(MaxSub,nP))) exit
    ! new vector: preconditioned residual, orthonormalized (twice)
    do ii=1,nP
      Den = Hd(ii)-Mu
      if (abs(Den) < 1.0e-2_wp) Den = sign(1.0e-2_wp,Den)
      Bv(ii,nB+1) = -r(ii)/Den
    end do
    do jj=1,nB
      Bv(:,nB+1) = Bv(:,nB+1)-dot_product(Bv(:,jj),Bv(:,nB+1))*Bv(:,jj)
    end do
    do jj=1,nB
      Bv(:,nB+1) = Bv(:,nB+1)-dot_product(Bv(:,jj),Bv(:,nB+1))*Bv(:,jj)
    end do
    v0 = sqrt(dot_product(Bv(:,nB+1),Bv(:,nB+1)))
    if (v0 < 1.0e-10_wp) exit
    Bv(:,nB+1) = Bv(:,nB+1)/v0
  end do
  XMx = maxval(abs(x))
  do ii=1,nP
    dR(Lp(ii),Lq(ii)) = x(ii)
    dR(Lq(ii),Lp(ii)) = -x(ii)
  end do
  if (Dbg_Print) write(u6,'(1X,A,I4,A,ES10.2,A,F8.3)') 'WMK AH Davidson: its',nB,'  |res|',RNrm,'  lambda',Lam
  deallocate(Bv,Sv,gv,Hd,x,r,HR,Rv,c)

contains

  subroutine HVec(b,sv_)
    real(kind=wp), intent(in) :: b(nP)
    real(kind=wp), intent(out) :: sv_(nP)
    integer(kind=iwp) :: m
    Rv(:,:) = Zero
    do m=1,nP
      Rv(Lp(m),Lq(m)) = b(m)
      Rv(Lq(m),Lp(m)) = -b(m)
    end do
    call SO_HessVec_T(Uc,Atc,Rv,HR)
    do m=1,nP
      sv_(m) = HR(Lp(m),Lq(m))
    end do
  end subroutine HVec

  !> lowest eigenvector of the damped AH matrix in the subspace; the
  !> step x (full space), mu, and the subspace coefficients cc of x
  subroutine Sub_Solve(Lm,xx,Mu_,cc)
    real(kind=wp), intent(in) :: Lm
    real(kind=wp), intent(out) :: xx(nP), Mu_, cc(MaxSub)
    real(kind=wp), allocatable :: M(:,:), Ev(:), Wk(:)
    real(kind=wp) :: Big, w0
    integer(kind=iwp) :: a, b, info, iSel
    allocate(M(nB+1,nB+1),Ev(nB+1),Wk(3*(nB+1)))
    M(:,:) = Zero
    do a=1,nB
      M(1,a+1) = Lm*dot_product(gv,Bv(:,a))
      M(a+1,1) = M(1,a+1)
      do b=1,nB
        M(a+1,b+1) = Half*(dot_product(Bv(:,a),Sv(:,b))+dot_product(Bv(:,b),Sv(:,a)))
      end do
    end do
    call DSYEV_('V','U',nB+1,M,nB+1,Ev,Wk,3*(nB+1),info)
    if (info /= 0) call Abend()
    ! the lowest eigenvector with a non-vanishing first component
    iSel = 1
    Big = maxval(abs(M(2:nB+1,1)))
    do a=1,nB+1
      if (abs(M(1,a)) > 1.0e-8_wp*max(Big,One)) then
        iSel = a
        exit
      end if
    end do
    w0 = M(1,iSel)
    Mu_ = Ev(iSel)
    cc(:) = Zero
    cc(1:nB) = M(2:nB+1,iSel)/(Lm*w0)
    xx(:) = Zero
    do a=1,nB
      xx(:) = xx(:)+cc(a)*Bv(:,a)
    end do
    deallocate(M,Ev,Wk)
  end subroutine Sub_Solve

end subroutine AH_Davidson

!> .true. in the iteration of a guard rejection (orbitals and CI restored)
function WMK_Restored(this) result(Res)
  class(WMK_Step_t),intent(in) :: this
  logical(kind=iwp) :: Res
  Res = this%Restored_Now
end function WMK_Restored

function WMK_Label(this) result(Label)
  class(WMK_Step_t),intent(in) :: this
  character(len=16) :: Label
  Label = 'WMK (dense)'
  if (this%Trust < 0.0_wp) Label = ''
end function WMK_Label

end module SO_WMK_Step
