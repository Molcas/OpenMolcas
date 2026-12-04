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
!>   The orbital step of the second-order optimizers (OPTImizer = SECOnd,
!>   SOSCi, WMK): the micro-iterations of the Werner-Meyer-Knowles method,
!>   uncoupled (Kreplin, Knowles, Werner 2019, Sec. II-III), or SO-SCI
!>   (Kreplin, Knowles, Werner 2020); dense matrices.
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

use MCSCF_Optimizer, only: Orbital_Step_t, SO_Method, SO_SOSCI, SX_Reset_QN, True_Min
use BLAS_wrappers, only: dgemm_, dswap_
use LAPACK_wrappers, only: dsyev_
use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Zero, Half
use Definitions, only: wp, iwp, u6

implicit none
private

!> L-BFGS memory of SO-SCI (KKW-II Sec. III: m = 10 pairs)
integer(kind=iwp), parameter :: LB_Max = 10
!> Terms of the Taylor series of exp(X) in Mat_Expm (|X| <= trust radius <= 1)
integer(kind=iwp), parameter :: nTaylor = 40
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
!> The keyword TRUEmin (True_Min) switches the guard off: second order to the
!> true minimum.
!> Disagree_Floor: below it d is converged noise (normal runs reach 1e-8 and less
!> within 2-3 steps; tests 104/398 sit at 1e-5 near convergence), so it never
!> trips the guard. Disagree_Factor: normal runs reduce d by 10-100 per step,
!> the smallest reduction seen in a normal run was 12 (n2 cc-pVTZ r = 0.549),
!> runs leaving the active space reduce it by less than 2 or let it grow.
real(kind=wp), parameter :: Disagree_Factor = 0.5_wp, Disagree_Floor = 1.0e-4_wp
!> L-BFGS pair acceptance: y.s > LB_Curv_Min |y||s| (positive curvature) and
!> s.(B s) > LB_Curv_Min |s|^2 with B the model Hessian updated by the pairs
!> before (the base Hessian of the AH step may be indefinite, so B s need not
!> be along a positive direction; such pairs are skipped)
real(kind=wp), parameter :: LB_Curv_Min = 1.0e-10_wp
!> Trust radius of SO-SCI (max element of a step): halved (not below
!> Trust_Min) if actual/predicted < 0.25, multiplied by Trust_Grow (up to
!> Trust_Max) if > 0.75 at the boundary; a predicted change below Pred_Min
!> carries no information (ratio 1/2: no change)
real(kind=wp), parameter :: Pred_Min = 1.0e-10_wp, Trust_Grow = 1.5_wp, Trust_Max = 1.0_wp, Trust_Min = 0.02_wp
!> ... the ratio limits (Fletcher, JJ84 Sec. III.A) and the fraction of the
!> trust radius at which a step counts as at the boundary
real(kind=wp), parameter :: Bound_Frac = 0.99_wp, Ratio_Bad = 0.25_wp, Ratio_Good = 0.75_wp

!> development printout of the second-order steps (RASSCF print level
!> IPRLOC(4) >= DEBUG; set in WMK_Init); the normal output is the
!> iteration table of RASSCF and WMK_Print_Settings
logical(kind=iwp) :: Dbg_Print = .false.

type, extends(Orbital_Step_t) :: WMK_Step_t
  real(kind=wp) :: Trust = 0.3_wp             !< largest element of one micro step dR
  real(kind=wp) :: Trust_Tot = Half         !< largest element of T = U - 1 in a macroiteration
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
  logical(kind=iwp) :: Locked = .false.        !< super-CI for the rest of the run (guard tripped, or too little memory)
  logical(kind=iwp) :: Rejected = .false.      !< the guard rejected a second-order step
  logical(kind=iwp) :: Mem_Locked = .false.    !< too little memory for the second-order steps
  logical(kind=iwp) :: Have_Solver_State = .false.  !< the CI solver saved its state at the switch
  logical(kind=iwp) :: Restored_Now = .false.  !< this iteration restored the switch (or start) orbitals
  real(kind=wp) :: E_Prev = Zero, E_Pred = Zero  !< energy and predicted E^(2) of the previous macroiteration
  logical(kind=iwp) :: Have_Prev = .false., At_Boundary = .false., Initialized = .false.
  integer(kind=iwp) :: Max_Micro = 30, Max_Internal = 10
  !> the second-order step (SO_Method of MCSCF_Optimizer, set in WMK_Init):
  !> SO_WMK (micro-iterations with CI steps) or SO_SOSCI (KKW-II SO-SCI: one AH
  !> step, exact Hessian for the active rotations, super-CI Hessian for the
  !> inactive-virtual ones)
  integer(kind=iwp) :: Method = 0
  !> SO-SCI L-BFGS memory (KKW-II Sec. III): steps LB_S and gradient changes
  !> LB_Y (nPar x LB_Max, the non-redundant rotations in a fixed order), the
  !> last step and gradient; cleared after a guard rejection
  real(kind=wp), allocatable :: LB_S(:,:), LB_Y(:,:), LB_XPrev(:), LB_GPrev(:)
  integer(kind=iwp) :: nLB = 0
  logical(kind=iwp) :: Have_LB_Prev = .false.
contains
  procedure :: step => WMK_Step
  procedure :: label => WMK_Label
  procedure :: restored => WMK_Restored
  procedure :: free => WMK_Free
end type WMK_Step_t

public :: Create_WMK_Step, WMK_Print_Settings, WMK_Step_t

contains

!> Make Step a WMK orbital step (Step must not be allocated)
subroutine Create_WMK_Step(Step)
  class(Orbital_Step_t), allocatable, intent(inout) :: Step
  allocate(WMK_Step_t :: Step)
end subroutine Create_WMK_Step

!> The orbital step of OPTImizer = SECOnd: super-CI (SXCTL) in the final
!> iteration, for unsupported cases (SO_Supported) and before the switch
!> (hybrid start, Switch_BLB_Default); second-order steps (WMK_Second_Order)
!> otherwise. Arguments as for SXCTL.
subroutine WMK_Step(this,CMO,OCC,D,P,PA,FI,FA,D1A,THMAX,IFINAL)
  use SO_Dense, only: SO_Memory_Need, SO_Supported
  use rasscf_global, only: CBLBM, NACPAR, NACPR2
  use RAS_Solver, only: Solver_Restore_State, Solver_Save_State
  use Active_Space_Check, only: Act_Deficit
  use Orbital_Spaces, only: nSym, nTot, nTot1, nTot2
  use stdalloc, only: mma_maxDBLE
  use Constants, only: One
  use Definitions, only: RtoB
  class(WMK_Step_t), intent(inout) :: this
  real(kind=wp), intent(inout) :: CMO(nTot2), OCC(nTot), P(NACPR2), FI(nTot1), FA(nTot1), THMAX
  real(kind=wp), intent(in) :: D(NACPAR), PA(NACPR2), D1A(nTot2)
  integer(kind=iwp), intent(in) :: IFINAL
  integer(kind=iwp) :: iRc, MaxDbl, nNeed
  real(kind=wp) :: Def, Def_Irr(8), Def_Irr_Sw(8), Def_Sw, Def_SX
  integer(kind=iwp), parameter :: MB = 1024**2  ! bytes per MB

  this%Restored_Now = .false.
  ! the orbitals were changed between the steps in a way that invalidates the
  ! history of the orbital step (SX_Reset_QN, e.g. SHANnon's localization and
  ! rotation of the active orbitals or an orbital exchange): the L-BFGS pairs
  ! (in the coordinates of the old orbitals) are dropped and the guard's
  ! disagreement test starts again; SXCTL, called below, clears the flag
  if (SX_Reset_QN) then
    this%nLB = 0
    this%Have_LB_Prev = .false.
    this%Disagree_Prev = huge(One)
  end if
  if (.not. this%Initialized) then
    call WMK_Init(this)
    call mma_allocate(this%CMO_Start,nTot2,Label='WMK_CMO0')
    this%CMO_Start(:) = CMO(1:nTot2)
  end if
  ! the switch is decided on the gradient of the previous super-CI step
  if ((.not. this%Switched) .and. (.not. this%Locked) .and. (this%Last_BLB < this%Switch_BLB)) then
    ! the second-order quantities must fit into the memory (MOLCAS_MEM);
    ! if they do not, super-CI steps for the rest of the run
    call mma_maxDBLE(MaxDbl)
    nNeed = SO_Memory_Need(this%Method == SO_SOSCI)
    if (nNeed > MaxDbl) then
      write(u6,'(6X,A,I0,A,I0,A)') 'Second-order steps need ',nNeed*RtoB/MB,' MB, available ',MaxDbl*RtoB/MB, &
                                   ' MB (MOLCAS_MEM): super-CI steps only'
      this%Locked = .true.
      this%Mem_Locked = .true.
    else
      this%Switched = .true.
      call mma_allocate(this%CMO_Switch,nTot2,Label='WMK_CMOS')
      this%CMO_Switch(:) = CMO(1:nTot2)
      ! the CI state that belongs to these orbitals (for a rejection)
      this%Have_Solver_State = Solver_Save_State()
      if (Dbg_Print) write(u6,'(1X,A,ES10.2,A)') 'WMK: max|BLB| below',this%Switch_BLB,': second-order steps from here'
    end if
  end if
  Def_Sw = Zero
  if ((IFINAL /= 0) .or. (.not. this%Switched) .or. (.not. SO_Supported())) then
    call SXCTL(CMO,OCC,D,P,PA,FI,FA,D1A,THMAX,IFINAL)
    this%Last_BLB = abs(CBLBM)
  else
    if (this%Method == SO_SOSCI) then
      call SOSCI_Second_Order(this,CMO,OCC,D,P,PA,FI,FA,D1A,THMAX,IFINAL)
    else
      call WMK_Second_Order(this,CMO,OCC,D,P,PA,FI,FA,D1A,THMAX,IFINAL)
    end if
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
      this%Rejected = .true.
      this%nLB = 0
      this%Have_LB_Prev = .false.
      ! the QN vectors of SXCTL refer to the orbitals of the rejected steps
      SX_Reset_QN = .true.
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
      call Add_Info('WMK_REJECT',[merge(One,Zero,this%Rejected)],1,8)
      ! and, only if it happened, that the run was held to super-CI for lack
      ! of memory (so the label is new only in tests that check it)
      if (this%Mem_Locked) call Add_Info('WMK_MEMLOCK',[One],1,8)
      ! and, likewise only if so, that the calculation is not covered by the
      ! second-order model (SO_Supported: super-CI steps throughout); the
      ! iteration count alone does not show it (verify skips ITER differences < 5)
      if (.not. SO_Supported()) call Add_Info('WMK_UNSUPPORTED',[One],1,8)
      call this%free()
    end if
  end if
end subroutine WMK_Step

!> Frees the arrays the step keeps across iterations: in the final iteration,
!> and from Free_Orbital_Step when the macro loop ends without one (RASSCF
!> stops on divergence or on differing CI and RASSCF energies)
subroutine WMK_Free(this)
  class(WMK_Step_t), intent(inout) :: this
  call mma_deallocate(this%CMO_Start,safe='*')
  call mma_deallocate(this%CMO_Switch,safe='*')
  call mma_deallocate(this%CMO_SX,safe='*')
  call mma_deallocate(this%LB_S,safe='*')
  call mma_deallocate(this%LB_Y,safe='*')
  call mma_deallocate(this%LB_XPrev,safe='*')
  call mma_deallocate(this%LB_GPrev,safe='*')
end subroutine WMK_Free

!> The settings of the second-order optimizer for the optimization
!> specifications of RASSCF (InpPri): left = indentation of that section.
!> The development switches (WMK_Init) are applied to a local object.
subroutine WMK_Print_Settings(left)
  use SO_Dense, only: SO_Supported
  integer(kind=iwp), intent(in) :: left
  character(len=40) :: Why
  character(len=24) :: FA, FN, FR
  type(WMK_Step_t) :: Tmp
  write(FA,'(A,I3.3,A)') '(',left,'X,A)'
  write(FN,'(A,I3.3,A)') '(',left,'X,A,T45,I6)'
  write(FR,'(A,I3.3,A)') '(',left,'X,A,T45,ES10.3)'
  call WMK_Init(Tmp)
  if (Tmp%Method == SO_SOSCI) then
    write(u6,FA) 'Optimizer: second order (SO-SCI, Kreplin-Knowles-Werner 2020)'
    write(u6,FN) '  L-BFGS update, pairs kept',LB_Max
  else
    write(u6,FA) 'Optimizer: second order (Werner-Meyer-Knowles, uncoupled)'
  end if
  write(u6,FR) '  super-CI steps while max BLB >',Tmp%Switch_BLB
  if (Tmp%Method == SO_SOSCI) then
    write(u6,FR) '  trust radius of a step',Tmp%Trust
  else
    write(u6,FR) '  trust radius of a micro step',Tmp%Trust
  end if
  if (Tmp%Method /= SO_SOSCI) write(u6,FR) '  trust radius of a macro iteration',Tmp%Trust_Tot
  if (Tmp%Guard) then
    write(u6,FA) '  stays in the active space of the starting orbitals'
  else
    write(u6,FA) '  active-space guard off: may leave the starting active space'
  end if
  if (.not. SO_Supported(Why)) write(u6,FA) '  not covered by the second-order model ('//trim(Why)//'): super-CI steps only'
end subroutine WMK_Print_Settings

!> The method (SO_Method: OPTImizer = SECOnd, SOSCi or WMK) and the guard
!> (off with TRUEmin) from MCSCF_Optimizer; the switch threshold and the
!> trust radii are the defaults of WMK_Step_t
subroutine WMK_Init(this)
  use output_ras, only: IPRLOC
  use PrintLevel, only: DEBUG
  class(WMK_Step_t), intent(inout) :: this
  this%Initialized = .true.
  Dbg_Print = (IPRLOC(4) >= DEBUG)
  this%Method = SO_Method
  this%Guard = .not. True_Min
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
                      SO_Is_Rotation, SO_Orbitals, SO_Pack_H2, SO_Rotate_Integrals, SO_Set_Densities, SO_SymGemm, Typ, Typ_Act, &
                      Typ_Inact
  use SO_Check_Mod, only: SO_Check_Requested
  use AS_Solver, only: AS_Info_t
  use RAS_Solver, only: Problem, Solver_Solve, Solver_State_RDMs
  use rasscf_global, only: iRoot, ITERSX, lRoots, NAC, NACPAR, NACPR2, nRoots, QNSTEP, QNUPDT, TMIN, Weight
  use CI_Input, only: NACTEL
  use Orbital_Spaces, only: nTot, nTot1, nTot2
  use Constants, only: One, Two, OneHalf
  class(WMK_Step_t), intent(inout) :: this
  real(kind=wp), intent(inout) :: CMO(nTot2), OCC(nTot), P(NACPR2), FI(nTot1), FA(nTot1)
  real(kind=wp), intent(in) :: D(NACPAR), PA(NACPR2), D1A(nTot2)
  real(kind=wp), intent(out) :: THMAX
  integer(kind=iwp), intent(in) :: IFINAL
  integer(kind=iwp) :: i, iInt, iMicro, k, nInt, nPar, p_, q_
  ! Tim: development timers: SXCTL, integrals, AH, CI step (H2 + solver), E2/gradient
  real(kind=wp) :: dE, E2, E2Old, GNorm, GThr, Ratio, T0, Tim(8), XMax
  integer(kind=iwp), allocatable :: Ip(:), Iq(:), Pp(:), Pq(:)
  real(kind=wp), allocatable :: At(:,:), C0(:), Dp(:), G(:,:), Pcur(:), Rm(:,:), Tm(:,:), Uint(:,:), Um(:,:), Unit_M(:,:), &
                                Wm(:,:), Xm(:,:)

  ! the densities and orbitals of this macroiteration (before SXCTL,
  ! which reorders P)
  call mma_allocate(C0,nTot2,Label='C0')
  call mma_allocate(Dp,NACPAR,Label='Dp')
  call mma_allocate(Pcur,NACPR2,Label='Pcur')
  C0(:) = CMO(1:nTot2)
  Dp(:) = D(1:NACPAR)
  Pcur(:) = P(1:NACPR2)
  Tim(:) = Zero
  call cpu_time(T0)
  call SXCTL(CMO,OCC,D,P,PA,FI,FA,D1A,THMAX,IFINAL)
  call Tick(1)
  if (.not. allocated(this%CMO_SX)) call mma_allocate(this%CMO_SX,nTot2,Label='WMK_CMOX')
  this%CMO_SX(:) = CMO(1:nTot2)
  ! SXCTL rotated the CI vectors on JOBIPH to its own active orbitals; back to
  ! those of C0, in which the CI steps of the micro-iterations are made
  call CI_Follow(this%CMO_SX,C0)

  call SO_Dense_Setup(Dp,Pcur)
  call SO_Orbitals(C0)
  call Tick(2)
  call mma_allocate(G,nOrbT,nOrbT,Label='G')
  call mma_allocate(At,nOrbT,nOrbT,Label='At')
  call mma_allocate(Rm,nOrbT,nOrbT,Label='Rm')
  call mma_allocate(Um,nOrbT,nOrbT,Label='Um')
  call mma_allocate(Tm,nOrbT,nOrbT,Label='Tm')
  call mma_allocate(Wm,nOrbT,nOrbT,Label='Wm')
  call mma_allocate(Xm,nOrbT,nOrbT,Label='Xm')
  call mma_allocate(Uint,nOrbT,nOrbT,Label='Uint')
  ! the unit matrix: an array, not a function result of size (nOrbT,nOrbT)
  ! (nvfortran sized such a result with a stale nOrbT and wrote past its end)
  call mma_allocate(Unit_M,nOrbT,nOrbT,Label='Unit_M')
  Unit_M(:,:) = Zero
  do i=1,nOrbT
    Unit_M(i,i) = One
  end do
  ! non-redundant rotations (all), and the internal ones (active-inactive)
  nPar = 0
  nInt = 0
  do p_=1,nOrbT
    do q_=1,p_-1
      if (.not. SO_Is_Rotation(p_,q_)) cycle
      nPar = nPar+1
      if ((Typ(p_) == Typ_Act) .and. (Typ(q_) == Typ_Inact)) nInt = nInt+1
    end do
  end do
  call mma_allocate(Pp,nPar,Label='Pp')
  call mma_allocate(Pq,nPar,Label='Pq')
  call mma_allocate(Ip,nInt,Label='Ip')
  call mma_allocate(Iq,nInt,Label='Iq')
  nPar = 0
  nInt = 0
  do p_=1,nOrbT
    do q_=1,p_-1
      if (.not. SO_Is_Rotation(p_,q_)) cycle
      nPar = nPar+1
      Pp(nPar) = p_
      Pq(nPar) = q_
      if ((Typ(p_) == Typ_Act) .and. (Typ(q_) == Typ_Inact)) then
        nInt = nInt+1
        Ip(nInt) = p_
        Iq(nInt) = q_
      end if
    end do
  end do

  ! 1. internal optimization with the exact energy
  Uint(:,:) = Unit_M(:,:)
  if (nInt > 0) then
    if (Dbg_Print) write(u6,'(1X,A)') 'WMK internal optimization:  iter      E              |g_int|'
    do iInt=1,this%Max_Internal
      Um(:,:) = Unit_M(:,:)
      call SO_Gradient_T(Um,G,At)
      GNorm = Zero
      do i=1,nInt
        GNorm = GNorm+G(Ip(i),Iq(i))**2
      end do
      GNorm = sqrt(GNorm)
      if (Dbg_Print) then
        Tm(:,:) = Um(:,:)-Unit_M(:,:)
        write(u6,'(1X,A,I8,F20.10,ES12.3)') 'WMK internal optimization:',iInt,SO_E2_Orbital(Tm),GNorm
      end if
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
  Um(:,:) = Unit_M(:,:)
  Tm(:,:) = Zero
  E2Old = SO_E2_Orbital(Tm)
  ! trust region of the macroiteration: actual against predicted change
  if (this%Have_Prev) then
    ! a vanishing predicted change carries no information (0/0): keep the radius
    if (abs(this%E_Pred-this%E_Prev) > 1.0e-10_wp) then
      Ratio = (E2Old-this%E_Prev)/(this%E_Pred-this%E_Prev)
    else
      Ratio = Half
    end if
    if (Ratio < Ratio_Bad) then
      this%Trust_Tot = max(0.05_wp,Half*this%Trust_Tot)
    else if ((Ratio > Ratio_Good) .and. this%At_Boundary) then
      this%Trust_Tot = min(OneHalf,OneHalf*this%Trust_Tot)
    end if
    if (Dbg_Print) write(u6,'(1X,A,F10.4,A,F8.4)') 'WMK: actual/predicted energy change',Ratio,'  trust radius',this%Trust_Tot
  end if
  this%E_Prev = E2Old
  this%At_Boundary = .false.
  E2 = E2Old
  GThr = Zero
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
      if (Max_Abs_Diff(nOrbT,Wm,Unit_M) <= this%Trust_Tot) exit
      Rm(:,:) = Half*Rm(:,:)
      XMax = Half*XMax
      this%At_Boundary = .true.
    end do
    Um(:,:) = Wm(:,:)
    Tm(:,:) = Um(:,:)-Unit_M(:,:)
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

  ! new orbitals C0 Uint U
  call SO_SymGemm('BB','N','N',One,Uint,Um,Zero,Wm)
  call Apply_Rotation(nOrbT,C0,Wm,CMO,THMAX)
  call SO_Dense_Free()
  call mma_deallocate(C0)
  call mma_deallocate(Dp)
  call mma_deallocate(Pcur)
  call mma_deallocate(G)
  call mma_deallocate(At)
  call mma_deallocate(Rm)
  call mma_deallocate(Um)
  call mma_deallocate(Tm)
  call mma_deallocate(Wm)
  call mma_deallocate(Xm)
  call mma_deallocate(Uint)
  call mma_deallocate(Unit_M)
  call mma_deallocate(Pp)
  call mma_deallocate(Pq)
  call mma_deallocate(Ip)
  call mma_deallocate(Iq)

  contains

  subroutine Tick(iT)
    integer(kind=iwp), intent(in) :: iT
    real(kind=wp) :: T1
    call cpu_time(T1)
    Tim(iT) = Tim(iT)+T1-T0
    T0 = T1
  end subroutine Tick

  !> Y = exp(X), see Mat_Expm
  subroutine Expm(X,Y)
    real(kind=wp), intent(in) :: X(nOrbT,nOrbT)
    real(kind=wp), intent(out) :: Y(nOrbT,nOrbT)
    call Mat_Expm(nOrbT,X,Y)
  end subroutine Expm

  !> AH step: Davidson; with MOLCAS_SO_CHECK=YES (development) also the
  !> explicit Hessian (AH_Solve_Dense), compared
  subroutine AH_Solve(nP,Lp,Lq,Uc,Atc,Gc,Trst,dR,XMx)
    integer(kind=iwp), intent(in) :: nP, Lp(nP), Lq(nP)
    real(kind=wp), intent(in) :: Uc(nOrbT,nOrbT), Atc(nOrbT,nOrbT), Gc(nOrbT,nOrbT), Trst
    real(kind=wp), intent(out) :: dR(nOrbT,nOrbT), XMx
    integer(kind=iwp) :: m
    real(kind=wp) :: DMx, XMx2
    ! QZ, QZ1: no BFGS correction for WMK (nQN = 0); allocated with size 1
    ! as in SOSCI_Second_Order, no zero-size automatic arrays
    real(kind=wp), allocatable :: dR2(:,:), Hd(:), HRc(:,:), QZ(:,:), QZ1(:)
    call mma_allocate(QZ,nP,1,Label='QZ')
    call mma_allocate(QZ1,1,Label='QZ1')
    QZ(:,:) = Zero
    QZ1(:) = Zero
    call AH_Davidson(nOrbT,nP,Lp,Lq,Uc,Atc,Gc,Trst,dR,XMx,0,QZ,QZ,QZ1,QZ1)
    call mma_deallocate(QZ)
    call mma_deallocate(QZ1)
    if (SO_Check_Requested()) then
      call mma_allocate(dR2,nOrbT,nOrbT,Label='dR2')
      call AH_Solve_Dense(nP,Lp,Lq,Uc,Atc,Gc,Trst,dR2,XMx2)
      write(u6,'(1X,A,2ES12.4,A,ES12.4)') 'WMK AH check: max|dR| Davidson/dense',XMx,XMx2,'  max|diff|',Max_Abs_Diff(nOrbT,dR,dR2)
      ! exact Hessian diagonal at U = 1 against unit-vector products (at the current U)
      call mma_allocate(Hd,nP,Label='Hd')
      call mma_allocate(HRc,nOrbT,nOrbT,Label='HRc')
      call SO_Hess_Diag(nP,Lp,Lq,Hd)
      DMx = Zero
      do m=1,nP
        dR2(:,:) = Zero
        dR2(Lp(m),Lq(m)) = One
        dR2(Lq(m),Lp(m)) = -One
        call SO_HessVec_T(Uc,Atc,dR2,HRc)
        DMx = max(DMx,abs(HRc(Lp(m),Lq(m))-Hd(m)))
      end do
      write(u6,'(1X,A,ES12.4,A,ES12.4)') 'WMK AH check: max|Hdiag(U=1) - H(U)_ii|',DMx,'  max|U-1|',Max_Abs_Diff(nOrbT,Uc,Unit_M)
      call mma_deallocate(Hd)
      call mma_deallocate(HRc)
      call mma_deallocate(dR2)
    end if
  end subroutine AH_Solve

  !> Augmented-Hessian step over the parameters (Lp(i),Lq(i)) at U, limited
  !> to the trust radius Trst (largest element); along the lowest
  !> eigenvector if its first component vanishes
  subroutine AH_Solve_Dense(nP,Lp,Lq,Uc,Atc,Gc,Trst,dR,XMx)
    integer(kind=iwp), intent(in) :: nP, Lp(nP), Lq(nP)
    real(kind=wp), intent(in) :: Uc(nOrbT,nOrbT), Atc(nOrbT,nOrbT), Gc(nOrbT,nOrbT), Trst
    real(kind=wp), intent(out) :: dR(nOrbT,nOrbT), XMx
    integer(kind=iwp) :: ii, info, jj, lWork
    real(kind=wp) :: Scal
    real(kind=wp), allocatable :: AH(:,:), Ev(:), HR(:,:), Work(:)
    call mma_allocate(AH,nP+1,nP+1,Label='AH')
    call mma_allocate(Ev,nP+1,Label='Ev')
    call mma_allocate(HR,nOrbT,nOrbT,Label='HR')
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
    call mma_allocate(Work,lWork,Label='Work')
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
    call mma_deallocate(AH)
    call mma_deallocate(Ev)
    call mma_deallocate(HR)
    call mma_deallocate(Work)
  end subroutine AH_Solve_Dense

  !> CI step with H^(2)(T) through the solver interface; new averaged densities
  subroutine CI_Step(Tc)
    real(kind=wp), intent(in) :: Tc(nOrbT,nOrbT)
    integer(kind=iwp) :: jRoot, kRoot
    real(kind=wp) :: E_Save, Ec2, Wgt
    logical(kind=iwp) :: R_Save
    type(AS_Info_t) :: CI_Info
    real(kind=wp), allocatable :: DStmp(:), Dtmp(:), Energy(:), g2(:), h1(:), PAtmp(:), Ptmp(:)
    call mma_allocate(h1,NACPAR,Label='h1')
    call mma_allocate(g2,NACPR2,Label='g2')
    call mma_allocate(Energy,lRoots,Label='Energy')
    call mma_allocate(Dtmp,NAC**2,Label='Dtmp')
    call mma_allocate(DStmp,NAC**2,Label='DStmp')
    call mma_allocate(Ptmp,NACPR2,Label='Ptmp')
    call mma_allocate(PAtmp,NACPR2,Label='PAtmp')
    call Tick(4)
    call SO_Pack_H2(Tc,NACTEL,h1,g2,Ec2)
    call Tick(6)
    ! the problem with H^(2)(T): its integrals in place of the current ones
    ! (exchanged, and back after the solve; no copy of the problem)
    E_Save = Problem%E_Core
    R_Save = Problem%Restart
    call DSWAP_(NACPAR,Problem%h1,1,h1,1)
    call DSWAP_(NACPR2,Problem%g2,1,g2,1)
    Problem%E_Core = Ec2
    Problem%Restart = .true.
    call Solver_Solve(Energy,CI_Info)
    call DSWAP_(NACPAR,Problem%h1,1,h1,1)
    call DSWAP_(NACPR2,Problem%g2,1,g2,1)
    Problem%E_Core = E_Save
    Problem%Restart = R_Save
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
    call mma_deallocate(h1)
    call mma_deallocate(g2)
    call mma_deallocate(Energy)
    call mma_deallocate(Dtmp)
    call mma_deallocate(DStmp)
    call mma_deallocate(Ptmp)
    call mma_deallocate(PAtmp)
  end subroutine CI_Step

  !> Gradient and Hessian at U (not 1) against finite differences of
  !> E^(2)(U exp(eps dR) - 1), fixed densities
  subroutine FD_Check_T()
    integer(kind=iwp) :: i
    real(kind=wp) :: E0, Em, Ep, Eps, gv, vHv
    real(kind=wp), allocatable :: HR(:,:), Up(:,:)
    call mma_allocate(Up,nOrbT,nOrbT,Label='Up')
    call mma_allocate(HR,nOrbT,nOrbT,Label='HR')
    Eps = 1.0e-4_wp
    Up(:,:) = Um(:,:)-Unit_M(:,:)
    E0 = SO_E2_Orbital(Up)
    HR(:,:) = Eps*Rm(:,:)
    call Expm(HR,Xm)
    call DGEMM_('N','N',nOrbT,nOrbT,nOrbT,One,Um,nOrbT,Xm,nOrbT,Zero,Up,nOrbT)
    Up(:,:) = Up(:,:)-Unit_M(:,:)
    Ep = SO_E2_Orbital(Up)
    HR(:,:) = -Eps*Rm(:,:)
    call Expm(HR,Xm)
    call DGEMM_('N','N',nOrbT,nOrbT,nOrbT,One,Um,nOrbT,Xm,nOrbT,Zero,Up,nOrbT)
    Up(:,:) = Up(:,:)-Unit_M(:,:)
    Em = SO_E2_Orbital(Up)
    call SO_HessVec_T(Um,At,Rm,HR)
    gv = Zero
    vHv = Zero
    do i=1,nPar
      gv = gv+Rm(Pp(i),Pq(i))*G(Pp(i),Pq(i))
      vHv = vHv+Rm(Pp(i),Pq(i))*HR(Pp(i),Pq(i))
    end do
    write(u6,'(1X,A,2ES16.8,A,2ES16.8)') 'WMK FD check at U: g.v anal/FD',gv,(Ep-Em)/(Two*Eps),'  v.H.v anal/FD',vHv, &
                                         (Ep+Em-Two*E0)/Eps**2
    call mma_deallocate(Up)
    call mma_deallocate(HR)
  end subroutine FD_Check_T

end subroutine WMK_Second_Order

!> Davidson solution of the damped AH problem (KKW-I Eq. 33)
!>   ( 0      lam g^T ) ( v0 )       ( v0 )
!>   ( lam g  H       ) ( v  ) = mu  ( v  ),   x = v / (lam v0),
!> i.e. g + (H - mu) x = 0, with lam >= 1 chosen by bisection (in the
!> subspace) so that max|x| <= Trst; Hessian-vector products only,
!> diagonal preconditioner (exact Hessian diagonal at U = 1)
subroutine AH_Davidson(nOrbT,nP,Lp,Lq,Uc,Atc,Gc,Trst,dR,XMx,nQN,QY,QW,QRY,QRW,IsA,nIter)
  use SO_Dense, only: SO_Hess_Diag, SO_Hess_Diag_Eff, SO_HessVec_Mixed, SO_HessVec_T
  use Constants, only: One, Two
  !> BFGS correction (SO-SCI with L-BFGS; nQN = 0 otherwise): B v = H v + sum_j
  !> [QY_j (QY_j.v)/QRY_j - QW_j (QW_j.v)/QRW_j] with nQN accepted pairs (QY:
  !> gradient changes, QW = B_(j-1) s_j, QRY = y.s > 0, QRW = s.W > 0)
  integer(kind=iwp), intent(in) :: nOrbT, nP, Lp(nP), Lq(nP), nQN
  real(kind=wp), intent(in) :: Uc(nOrbT,nOrbT), Atc(nOrbT,nOrbT), Gc(nOrbT,nOrbT), Trst, QY(nP,nQN), QW(nP,nQN), QRY(nQN), QRW(nQN)
  real(kind=wp), intent(out) :: dR(nOrbT,nOrbT), XMx
  !> SO-SCI (optional): the mask of the active rotations; the mixed Hessian
  !> (SO_HessVec_Mixed) at U = 1 is used then (Uc, Atc not referenced)
  logical(kind=iwp), intent(in), optional :: IsA(nOrbT,nOrbT)
  integer(kind=iwp), intent(out), optional :: nIter  !< Davidson iterations used
  integer(kind=iwp) :: iBis, ii, iIt, jj, nB
  real(kind=wp) :: Den, Gnrm, Hi, Lam, Lo, Mu, RNrm, Tol, v0
  real(kind=wp), allocatable :: Bv(:,:), c(:), gv(:), Hd(:), HdE(:), HR(:,:), r(:), Rv(:,:), Sv(:,:), x(:)
  integer(kind=iwp), parameter :: MaxSub = 40
  call mma_allocate(Bv,nP,MaxSub,Label='Bv')
  call mma_allocate(Sv,nP,MaxSub,Label='Sv')
  call mma_allocate(gv,nP,Label='gv')
  call mma_allocate(Hd,nP,Label='Hd')
  call mma_allocate(x,nP,Label='x')
  call mma_allocate(r,nP,Label='r')
  call mma_allocate(HR,nOrbT,nOrbT,Label='HR')
  call mma_allocate(Rv,nOrbT,nOrbT,Label='Rv')
  call mma_allocate(c,MaxSub,Label='c')
  do ii=1,nP
    gv(ii) = Gc(Lp(ii),Lq(ii))
  end do
  call SO_Hess_Diag(nP,Lp,Lq,Hd)
  if (present(IsA)) then
    ! preconditioner: exact diagonal for the active rotations, effective otherwise
    call mma_allocate(HdE,nP,Label='AH_HdE')
    call SO_Hess_Diag_Eff(nP,Lp,Lq,HdE)
    do ii=1,nP
      if (.not. IsA(Lp(ii),Lq(ii))) Hd(ii) = HdE(ii)
    end do
    call mma_deallocate(HdE)
  end if
  if (present(nIter)) nIter = 0
  Gnrm = sqrt(dot_product(gv,gv))
  dR(:,:) = Zero
  XMx = Zero
  if (Gnrm < 1.0e-14_wp) then
    call mma_deallocate(Bv)
    call mma_deallocate(Sv)
    call mma_deallocate(gv)
    call mma_deallocate(Hd)
    call mma_deallocate(x)
    call mma_deallocate(r)
    call mma_deallocate(HR)
    call mma_deallocate(Rv)
    call mma_deallocate(c)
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
  if (present(nIter)) nIter = nB
  call mma_deallocate(Bv)
  call mma_deallocate(Sv)
  call mma_deallocate(gv)
  call mma_deallocate(Hd)
  call mma_deallocate(x)
  call mma_deallocate(r)
  call mma_deallocate(HR)
  call mma_deallocate(Rv)
  call mma_deallocate(c)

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
    if (present(IsA)) then
      call SO_HessVec_Mixed(IsA,Rv,HR)
    else
      call SO_HessVec_T(Uc,Atc,Rv,HR)
    end if
    do m=1,nP
      sv_(m) = HR(Lp(m),Lq(m))
    end do
    do m=1,nQN
      sv_(:) = sv_(:)+QY(:,m)*(dot_product(QY(:,m),b)/QRY(m))-QW(:,m)*(dot_product(QW(:,m),b)/QRW(m))
    end do
  end subroutine HVec

  !> lowest eigenvector of the damped AH matrix in the subspace; the
  !> step x (full space), mu, and the subspace coefficients cc of x
  subroutine Sub_Solve(Lm,xx,Mu_,cc)
    real(kind=wp), intent(in) :: Lm
    real(kind=wp), intent(out) :: xx(nP), Mu_, cc(MaxSub)
    integer(kind=iwp) :: a, b, info, iSel
    real(kind=wp) :: Big, w0
    real(kind=wp), allocatable :: Ev(:), M(:,:), Wk(:)
    call mma_allocate(M,nB+1,nB+1,Label='M')
    call mma_allocate(Ev,nB+1,Label='Ev')
    call mma_allocate(Wk,3*(nB+1),Label='Wk')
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
    call mma_deallocate(M)
    call mma_deallocate(Ev)
    call mma_deallocate(Wk)
  end subroutine Sub_Solve

end subroutine AH_Davidson

!> One SO-SCI orbital step (KKW-II Sec. II.C, Eqs. 21-29), development
!> version on the dense quantities of SO_Dense: at the current orbitals an
!> augmented-Hessian step (AH_Davidson, damping by the trust radius Trust)
!> with the exact Hessian between active rotations and the super-CI model
!> Hessian (SO_Build_Eff) for all blocks with an inactive-virtual rotation;
!> no CI steps (the CI follows in the next macro iteration); the orbital-CI
!> coupling comes from L-BFGS across the macro iterations (KKW-II Sec. III):
!> the model Hessian is updated by up to LB_Max pairs (step, gradient change);
!> pairs without positive curvature (y.s) or with s.(B s) not positive for the
!> updated model are skipped, since the base Hessian may be indefinite. The trust
!> radius is adapted from actual/predicted energy changes between macro
!> iterations. SXCTL is called first for the bookkeeping and the guard.
!> Arguments as for WMK_Second_Order.
subroutine SOSCI_Second_Order(this,CMO,OCC,D,P,PA,FI,FA,D1A,THMAX,IFINAL)
  use SO_Dense, only: nOrbT, SO_Build_Eff, SO_Dense_Free, SO_Dense_Setup, SO_Gradient, SO_HessVec_Mixed, SO_Is_Rotation, &
                      SO_Orbitals, Typ, Typ_Act
  use rasscf_global, only: ECAS, ITERSX, NACPAR, NACPR2, QNSTEP, QNUPDT, TMIN
  use Orbital_Spaces, only: nTot, nTot1, nTot2
  class(WMK_Step_t), intent(inout) :: this
  real(kind=wp), intent(inout) :: CMO(nTot2), OCC(nTot), P(NACPR2), FI(nTot1), FA(nTot1)
  real(kind=wp), intent(in) :: D(NACPAR), PA(NACPR2), D1A(nTot2)
  real(kind=wp), intent(out) :: THMAX
  integer(kind=iwp), intent(in) :: IFINAL
  integer(kind=iwp) :: i, j, nIt, nPar, nQ, p_, q_
  real(kind=wp) :: E0, gx, Ratio, xHx, XMax
  integer(kind=iwp), allocatable :: Pp(:), Pq(:)
  real(kind=wp), allocatable :: C0(:), Dp(:), Dum(:,:), FI0(:), G(:,:), gv(:), HR(:,:), Pcur(:), QRW(:), QRY(:), QW(:,:), QY(:,:), &
                                Rm(:,:), Wm(:,:), xv(:)
  logical(kind=iwp), allocatable :: IsA(:,:)

  ! the densities and orbitals of this macro iteration (before SXCTL, which reorders P)
  call mma_allocate(C0,nTot2,Label='SOSCI_C0')
  call mma_allocate(Dp,NACPAR,Label='SOSCI_D')
  call mma_allocate(Pcur,NACPR2,Label='SOSCI_P')
  call mma_allocate(FI0,nTot1,Label='SOSCI_FI')
  C0(:) = CMO(:)
  Dp(:) = D(:)
  Pcur(:) = P(:)
  FI0(:) = FI(:)  ! AO basis (after TRACTL2); SXCTL changes FI
  call SXCTL(CMO,OCC,D,P,PA,FI,FA,D1A,THMAX,IFINAL)
  if (.not. allocated(this%CMO_SX)) call mma_allocate(this%CMO_SX,nTot2,Label='WMK_CMOX')
  this%CMO_SX(:) = CMO(:)

  call SO_Dense_Setup(Dp,Pcur)
  call SO_Orbitals(C0,FI0)
  call SO_Build_Eff()
  ! the non-redundant rotations; the active ones (with an active orbital)
  nPar = 0
  do p_=1,nOrbT
    do q_=1,p_-1
      if (SO_Is_Rotation(p_,q_)) nPar = nPar+1
    end do
  end do
  call mma_allocate(Pp,nPar,Label='SOSCI_Pp')
  call mma_allocate(Pq,nPar,Label='SOSCI_Pq')
  call mma_allocate(IsA,nOrbT,nOrbT,Label='SOSCI_IsA')
  IsA(:,:) = .false.
  nPar = 0
  do p_=1,nOrbT
    do q_=1,p_-1
      if (.not. SO_Is_Rotation(p_,q_)) cycle
      nPar = nPar+1
      Pp(nPar) = p_
      Pq(nPar) = q_
      IsA(p_,q_) = (Typ(p_) == Typ_Act) .or. (Typ(q_) == Typ_Act)
      IsA(q_,p_) = IsA(p_,q_)
    end do
  end do

  ! trust radius from the previous step: actual against predicted change
  ! the energy of the current orbitals and CI (the dense SO_Energy needs all integrals)
  E0 = ECAS
  if (this%Have_Prev) then
    if (abs(this%E_Pred-this%E_Prev) > Pred_Min) then
      Ratio = (E0-this%E_Prev)/(this%E_Pred-this%E_Prev)
    else
      Ratio = Half
    end if
    if (Ratio < Ratio_Bad) then
      this%Trust = max(Trust_Min,Half*this%Trust)
    else if ((Ratio > Ratio_Good) .and. this%At_Boundary) then
      this%Trust = min(Trust_Max,Trust_Grow*this%Trust)
    end if
    if (Dbg_Print) write(u6,'(1X,A,F10.4,A,F8.4)') 'SOSCI: actual/predicted energy change',Ratio,'  trust radius',this%Trust
  end if

  ! the AH step and its predicted energy E0 + g.x + 1/2 x.H.x
  call mma_allocate(G,nOrbT,nOrbT,Label='SOSCI_G')
  call mma_allocate(HR,nOrbT,nOrbT,Label='SOSCI_HR')
  call mma_allocate(Rm,nOrbT,nOrbT,Label='SOSCI_R')
  call mma_allocate(Wm,nOrbT,nOrbT,Label='SOSCI_W')
  call mma_allocate(Dum,nOrbT,nOrbT,Label='SOSCI_Dum')
  Dum(:,:) = Zero
  call SO_Gradient(G)
  call mma_allocate(gv,nPar,Label='SOSCI_gv')
  call mma_allocate(xv,nPar,Label='SOSCI_xv')
  do i=1,nPar
    gv(i) = G(Pp(i),Pq(i))
  end do
  ! L-BFGS: a new pair (step, gradient change) if the curvature is positive
  if (.not. allocated(this%LB_S)) then
    call mma_allocate(this%LB_S,nPar,LB_Max,Label='LB_S')
    call mma_allocate(this%LB_Y,nPar,LB_Max,Label='LB_Y')
    call mma_allocate(this%LB_XPrev,nPar,Label='LB_XPrev')
    call mma_allocate(this%LB_GPrev,nPar,Label='LB_GPrev')
    this%nLB = 0
    this%Have_LB_Prev = .false.
  end if
  if (this%Have_LB_Prev) then
    xv(:) = gv(:)-this%LB_GPrev(:)
    if (dot_product(xv,this%LB_XPrev) > LB_Curv_Min*sqrt(dot_product(xv,xv)*dot_product(this%LB_XPrev,this%LB_XPrev))) then
      if (this%nLB == LB_Max) then
        this%LB_S(:,1:LB_Max-1) = this%LB_S(:,2:LB_Max)
        this%LB_Y(:,1:LB_Max-1) = this%LB_Y(:,2:LB_Max)
        this%nLB = LB_Max-1
      end if
      this%nLB = this%nLB+1
      this%LB_S(:,this%nLB) = this%LB_XPrev(:)
      this%LB_Y(:,this%nLB) = xv(:)
    end if
  end if
  ! the BFGS-updated model Hessian B = H0 + sum over the accepted pairs j of
  ! [y_j y_j^T/(y_j.s_j) - W_j W_j^T/(s_j.W_j)], W_j = B_(j-1) s_j; a pair with
  ! s_j.W_j <= LB_Curv_Min |s_j|^2 is skipped (see LB_Curv_Min)
  call mma_allocate(QY,nPar,max(1,this%nLB),Label='SOSCI_QY')
  call mma_allocate(QW,nPar,max(1,this%nLB),Label='SOSCI_QW')
  call mma_allocate(QRY,max(1,this%nLB),Label='SOSCI_QRY')
  call mma_allocate(QRW,max(1,this%nLB),Label='SOSCI_QRW')
  nQ = 0
  do j=1,this%nLB
    call Model_HVec(this%LB_S(:,j),QW(:,nQ+1),nQ)
    QRW(nQ+1) = dot_product(this%LB_S(:,j),QW(:,nQ+1))
    if (QRW(nQ+1) <= LB_Curv_Min*dot_product(this%LB_S(:,j),this%LB_S(:,j))) cycle
    nQ = nQ+1
    QY(:,nQ) = this%LB_Y(:,j)
    QRY(nQ) = dot_product(this%LB_Y(:,j),this%LB_S(:,j))
  end do
  call AH_Davidson(nOrbT,nPar,Pp,Pq,Dum,Dum,G,this%Trust,Rm,XMax,nQ,QY,QW,QRY,QRW,IsA=IsA,nIter=nIt)
  do i=1,nPar
    xv(i) = Rm(Pp(i),Pq(i))
  end do
  call Model_HVec(xv,gv,nQ)
  gx = Zero
  xHx = Zero
  do i=1,nPar
    gx = gx+G(Pp(i),Pq(i))*xv(i)
    xHx = xHx+gv(i)*xv(i)
  end do
  ! for the next pair: this step and this gradient
  this%LB_XPrev(:) = xv(:)
  do i=1,nPar
    this%LB_GPrev(i) = G(Pp(i),Pq(i))
  end do
  this%Have_LB_Prev = .true.
  this%E_Prev = E0
  this%E_Pred = E0+gx+Half*xHx
  this%Have_Prev = .true.
  this%At_Boundary = (XMax >= Bound_Frac*this%Trust)
  if (Dbg_Print) write(u6,'(1X,A,F20.10,A,ES11.3,A,I4)') 'SOSCI: E',E0,'  predicted change',gx+Half*xHx,'  Davidson its',nIt

  ! new orbitals C0 exp(R) (Rm was workspace of Model_HVec: rebuild it from the step)
  Rm(:,:) = Zero
  do i=1,nPar
    Rm(Pp(i),Pq(i)) = xv(i)
    Rm(Pq(i),Pp(i)) = -xv(i)
  end do
  call Mat_Expm(nOrbT,Rm,Wm)
  call Apply_Rotation(nOrbT,C0,Wm,CMO,THMAX)
  ! SXCTL rotated the CI vectors on JOBIPH to its own active orbitals: to the
  ! active orbitals of this step instead (the start vector of the next CI)
  call CI_Follow(this%CMO_SX,CMO)
  ! the iteration table: second-order step, Davidson iterations in the SX column
  ITERSX = nIt
  QNSTEP = 'SO'
  QNUPDT = ' NO'
  TMIN = Zero
  call SO_Dense_Free()
  call mma_deallocate(C0)
  call mma_deallocate(Dp)
  call mma_deallocate(Pcur)
  call mma_deallocate(FI0)
  call mma_deallocate(Pp)
  call mma_deallocate(Pq)
  call mma_deallocate(IsA)
  call mma_deallocate(G)
  call mma_deallocate(HR)
  call mma_deallocate(Rm)
  call mma_deallocate(Wm)
  call mma_deallocate(Dum)
  call mma_deallocate(gv)
  call mma_deallocate(xv)
  call mma_deallocate(QY)
  call mma_deallocate(QW)
  call mma_deallocate(QRY)
  call mma_deallocate(QRW)

  contains

  !> w = B_k v for the model Hessian with the first k accepted BFGS pairs (QY, QW,
  !> QRY, QRW; parameter space)
  subroutine Model_HVec(v,w,k)
    real(kind=wp), intent(in) :: v(nPar)
    real(kind=wp), intent(out) :: w(nPar)
    integer(kind=iwp), intent(in) :: k
    integer(kind=iwp) :: m
    Rm(:,:) = Zero
    do m=1,nPar
      Rm(Pp(m),Pq(m)) = v(m)
      Rm(Pq(m),Pp(m)) = -v(m)
    end do
    call SO_HessVec_Mixed(IsA,Rm,HR)
    do m=1,nPar
      w(m) = HR(Pp(m),Pq(m))
    end do
    do m=1,k
      w(:) = w(:)+QY(:,m)*(dot_product(QY(:,m),v)/QRY(m))-QW(:,m)*(dot_product(QW(:,m),v)/QRW(m))
    end do
  end subroutine Model_HVec

end subroutine SOSCI_Second_Order

!> Y = exp(X) for an antisymmetric, irrep-blocked X (n = nOrbT of SO_Dense),
!> by the Taylor series (nTaylor terms; |X| is limited by the trust radii)
subroutine Mat_Expm(n,X,Y)
  use SO_Dense, only: SO_SymGemm
  use Constants, only: One
  integer(kind=iwp), intent(in) :: n
  real(kind=wp), intent(in) :: X(n,n)
  real(kind=wp), intent(out) :: Y(n,n)
  integer(kind=iwp) :: m
  real(kind=wp), allocatable :: Term(:,:), Tmp(:,:)
  call mma_allocate(Term,n,n,Label='Expm_Term')
  call mma_allocate(Tmp,n,n,Label='Expm_Tmp')
  Term(:,:) = Zero
  do m=1,n
    Term(m,m) = One
  end do
  Y(:,:) = Term(:,:)
  do m=1,nTaylor
    call SO_SymGemm('BB','N','N',One/real(m,kind=wp),Term,X,Zero,Tmp)
    Term(:,:) = Tmp(:,:)
    Y(:,:) = Y(:,:)+Term(:,:)
  end do
  call mma_deallocate(Term)
  call mma_deallocate(Tmp)
end subroutine Mat_Expm

!> New orbitals CMO = C0 W per irrep (W: n x n over the global orbital index of
!> SO_Dense, irrep-blocked); THMAX = max|W - 1|, and ROTMAX (the convergence
!> test of RASSCF, set by SXCTL for its super-CI step) = the largest element
!> of W - 1 with its sign
!> max |A - B| over all elements of two n x n matrices (no array temporary)
function Max_Abs_Diff(n,A,B) result(XMx)
  integer(kind=iwp), intent(in) :: n
  real(kind=wp), intent(in) :: A(n,n), B(n,n)
  real(kind=wp) :: XMx
  integer(kind=iwp) :: i, j
  XMx = Zero
  do j=1,n
    do i=1,n
      XMx = max(XMx,abs(A(i,j)-B(i,j)))
    end do
  end do
end function Max_Abs_Diff

subroutine Apply_Rotation(n,C0,W,CMO,THMAX)
  use SO_Integrals, only: nOrbSO
  use Orbital_Spaces, only: nBas, nSym, nTot2
  use rasscf_global, only: ROTMAX
  use Constants, only: One
  integer(kind=iwp), intent(in) :: n
  real(kind=wp), intent(in) :: C0(nTot2), W(n,n)
  real(kind=wp), intent(out) :: CMO(nTot2), THMAX
  integer(kind=iwp) :: iOffC, iOffG, iSym, Loc2(2), m, nB
  real(kind=wp), allocatable :: X(:,:)
  CMO(:) = C0(:)
  iOffC = 0
  iOffG = 0
  do iSym=1,nSym
    m = nOrbSO(iSym)
    nB = nBas(iSym)
    if (m > 0) call DGEMM_('N','N',nB,m,m,One,C0(iOffC+1),nB,W(iOffG+1,iOffG+1),n,Zero,CMO(iOffC+1),nB)
    iOffC = iOffC+nB**2
    iOffG = iOffG+m
  end do
  call mma_allocate(X,n,n,Label='Rot_X')
  X(:,:) = W(:,:)
  do m=1,n
    X(m,m) = X(m,m)-One
  end do
  THMAX = maxval(abs(X))
  Loc2(:) = maxloc(abs(X))
  ROTMAX = X(Loc2(1),Loc2(2))
  call mma_deallocate(X)
end subroutine Apply_Rotation

!> The CI vectors on JOBIPH follow the active orbitals from C_From to C_To:
!> TraCI_Master with their overlap (Ovlp), as SXCTL does for its own step.
!> SXCTL, called first in a second-order iteration for its bookkeeping,
!> rotates the CI vectors to the super-CI orbitals; the second-order steps take
!> other orbitals, so the CI start vectors must follow those (otherwise the next
!> CI starts from a vector in another active basis). Only for solvers with CI
!> vectors (the others are not rotated by SXCTL either)
subroutine CI_Follow(C_From,C_To)
  use RAS_Solver, only: Solver_Has_CI_Vectors
  use rasscf_global, only: IADR15, NAC
  use rasscf_files, only: JOBIPH
  use CI_Input, only: NACTEL
  use Orbital_Spaces, only: nTot2
  real(kind=wp), intent(in) :: C_From(nTot2), C_To(nTot2)
  integer(kind=iwp) :: iDisk
  real(kind=wp), allocatable :: SMat(:)
  if ((NACTEL == 0) .or. (.not. Solver_Has_CI_Vectors())) return
  call mma_allocate(SMat,NAC**2,Label='CIF_SMat')
  call Ovlp(1,C_From,C_To,SMat)
  iDisk = IADR15(4)
  call TraCI_Master(iDisk,JOBIPH,SMat)
  call mma_deallocate(SMat)
end subroutine CI_Follow

!> .true. in the iteration of a guard rejection (orbitals and CI restored)
function WMK_Restored(this) result(Res)
  class(WMK_Step_t), intent(in) :: this
  logical(kind=iwp) :: Res
  Res = this%Restored_Now
end function WMK_Restored

function WMK_Label(this) result(Label)
  class(WMK_Step_t), intent(in) :: this
  character(len=16) :: Label
  Label = 'WMK (dense)'
  if (this%Trust < Zero) Label = ''
end function WMK_Label

end module SO_WMK_Step
