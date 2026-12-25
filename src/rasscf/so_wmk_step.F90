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

use MCSCF_Optimizer, only: Orbital_Step_t, SO_COUPLED, SO_Method, SO_SOSCI, SX_Reset_QN, True_Min
use SO_Dense, only: nOrbT, SO_Build_Eff, SO_Dense_Free, SO_Dense_Setup, SO_E2_Orbital, SO_Gradient, SO_Gradient_T, SO_Hess_Diag, &
                    SO_Hess_Diag_Eff, SO_HessVec_Mixed, SO_HessVec_T, SO_Is_Rotation, SO_Memory_Need, SO_Orbitals, SO_Pack_H2, &
                    SO_Rotate_Integrals, SO_Set_Densities, SO_Supported, SO_SymGemm, Typ, Typ_Act, Typ_Inact
use rasscf_global, only: CBLBM, ECAS, IADR15, iRoot, ITERSX, lRoots, NAC, NACPAR, NACPR2, nRoots, QNSTEP, QNUPDT, ROTMAX, TMIN, &
                         Weight
use RAS_Solver, only: Problem, Solver_CI_HDiag, Solver_CI_Length, Solver_Has_CI_Vectors, Solver_Put_CI, Solver_Restore_State, &
                      Solver_Save_State, Solver_Solve, Solver_State_RDMs
use SO_OneStep, only: Cv, ESt, nCI, OS_CI_Gradient, OS_Free, OS_HessVec, OS_Project, OS_Setup, OS_Supported, Wt
use CI_Input, only: NACTEL
use CI_Lib_Checks, only: CI_Tim_Calls, CI_Tim_HPsi
use Orbital_Spaces, only: nBas, nSym, nTot, nTot1, nTot2
use BLAS_wrappers, only: dgemm_, dswap_
use LAPACK_wrappers, only: dsyev_
use stdalloc, only: mma_allocate, mma_deallocate, mma_maxDBLE
use Constants, only: Zero, One, Two, Half, OneHalf
use Definitions, only: wp, iwp, u6, RtoB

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

!> Subspace size of the coupled AH step of the one-step method (its subspace
!> vectors hold the orbital rotations and one CI vector per averaged state)
integer(kind=iwp), parameter :: MaxSub_OS = 40

!> Context of the Hessian-vector products passed to AH_Core (module
!> procedures, not internal ones, as actual arguments): Orb_* of the orbital
!> step (AH_Davidson: the parameters Orb_Lp/Orb_Lq, mixed Hessian with
!> Orb_IsA or the WMK Hessian at Orb_Uc/Orb_Atc, nQN BFGS pairs, work
!> arrays), OSc_* of the one-step step (OneStep_Second_Order: nPar orbital
!> parameters OSc_Pp/OSc_Pq, then the CI updates of the nAv averaged states
!> OSc_Av, nCI each; work arrays)
integer(kind=iwp) :: Orb_nQN = 0, OSc_nAv = 0, OSc_nPar = 0
logical(kind=iwp) :: Orb_Mixed = .false.
integer(kind=iwp), allocatable :: Orb_Lp(:), Orb_Lq(:), OSc_Av(:), OSc_Pp(:), OSc_Pq(:)
real(kind=wp), allocatable :: Orb_Atc(:,:), Orb_HR(:,:), Orb_QRW(:), Orb_QRY(:), Orb_QW(:,:), Orb_QY(:,:), Orb_Rv(:,:), &
                              Orb_Uc(:,:), OSc_dc(:,:), OSc_Hdc(:,:), OSc_HR(:,:), OSc_Rm(:,:)
logical(kind=iwp), allocatable :: Orb_IsA(:,:)

abstract interface
  !> s = H b (AH_Core)
  subroutine AH_HVec_I(b,sv)
    import :: wp
    real(kind=wp), intent(in) :: b(:)
    real(kind=wp), intent(out) :: sv(:)
  end subroutine AH_HVec_I
  !> the length of a step that the trust radius limits (AH_Core)
  function AH_Len_I(x) result(XLen)
    import :: wp
    real(kind=wp), intent(in) :: x(:)
    real(kind=wp) :: XLen
  end function AH_Len_I
  !> a constraint applied to the new subspace vectors (AH_Core)
  subroutine AH_Project_I(v)
    import :: wp
    real(kind=wp), intent(inout) :: v(:)
  end subroutine AH_Project_I
end interface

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
  !> one-step method requested but not applicable (OS_Supported) or too
  !> little memory: SO-SCI steps instead (labels ONESTEP_UNSUPPORTED,
  !> ONESTEP_MEMLOCK only if so)
  logical(kind=iwp) :: OS_Unsupported = .false., OS_Mem_Locked = .false.
contains
  procedure :: step => WMK_Step
  procedure :: label => WMK_Label
  procedure :: restored => WMK_Restored
  procedure :: free => WMK_Free
end type WMK_Step_t

public :: AH_Core, Create_WMK_Step, Max_Abs_Len, Orb_HVec, Orb_Precond, OS_Flat_HVec, OS_Flat_Len, OS_Flat_Project, Rotation_List, &
          WMK_Print_Settings, WMK_Step_t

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
  use Active_Space_Check, only: Act_Deficit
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
    if (this%Method == SO_COUPLED) call OneStep_Check(this,MaxDbl)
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
    if (this%Method == SO_COUPLED) then
      call OneStep_Second_Order(this,CMO,OCC,D,P,PA,FI,FA,D1A,THMAX,IFINAL)
    else if (this%Method == SO_SOSCI) then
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
      ! the one-step method, if requested, could not be used (only if so)
      if (this%OS_Unsupported) call Add_Info('ONESTEP_UNSUPPORTED',[One],1,8)
      if (this%OS_Mem_Locked) call Add_Info('ONESTEP_MEMLOCK',[One],1,8)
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
  use SO_Check_Mod, only: SO_Check_Requested
  use AS_Solver, only: AS_Info_t
  class(WMK_Step_t), intent(inout) :: this
  real(kind=wp), intent(inout) :: CMO(nTot2), OCC(nTot), P(NACPR2), FI(nTot1), FA(nTot1)
  real(kind=wp), intent(in) :: D(NACPAR), PA(NACPR2), D1A(nTot2)
  real(kind=wp), intent(out) :: THMAX
  integer(kind=iwp), intent(in) :: IFINAL
  integer(kind=iwp) :: i, iInt, iMicro, k, n_Int, nPar, p_, q_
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
  n_Int = 0
  do p_=1,nOrbT
    do q_=1,p_-1
      if (.not. SO_Is_Rotation(p_,q_)) cycle
      nPar = nPar+1
      if ((Typ(p_) == Typ_Act) .and. (Typ(q_) == Typ_Inact)) n_Int = n_Int+1
    end do
  end do
  call mma_allocate(Pp,nPar,Label='Pp')
  call mma_allocate(Pq,nPar,Label='Pq')
  call mma_allocate(Ip,n_Int,Label='Ip')
  call mma_allocate(Iq,n_Int,Label='Iq')
  nPar = 0
  n_Int = 0
  do p_=1,nOrbT
    do q_=1,p_-1
      if (.not. SO_Is_Rotation(p_,q_)) cycle
      nPar = nPar+1
      Pp(nPar) = p_
      Pq(nPar) = q_
      if ((Typ(p_) == Typ_Act) .and. (Typ(q_) == Typ_Inact)) then
        n_Int = n_Int+1
        Ip(n_Int) = p_
        Iq(n_Int) = q_
      end if
    end do
  end do

  ! 1. internal optimization with the exact energy
  Uint(:,:) = Unit_M(:,:)
  if (n_Int > 0) then
    if (Dbg_Print) write(u6,'(1X,A)') 'WMK internal optimization:  iter      E              |g_int|'
    do iInt=1,this%Max_Internal
      Um(:,:) = Unit_M(:,:)
      call SO_Gradient_T(Um,G,At)
      GNorm = Zero
      do i=1,n_Int
        GNorm = GNorm+G(Ip(i),Iq(i))**2
      end do
      GNorm = sqrt(GNorm)
      if (Dbg_Print) then
        Tm(:,:) = Um(:,:)-Unit_M(:,:)
        write(u6,'(1X,A,I8,F20.10,ES12.3)') 'WMK internal optimization:',iInt,SO_E2_Orbital(Tm),GNorm
      end if
      if (GNorm < 1.0e-6_wp) exit
      call Tick(5)
      call AH_Solve(n_Int,Ip,Iq,Um,At,G,this%Trust,Rm,XMax)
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

!> Davidson solution of the damped AH problem (KKW-I Eq. 33) for the
!> orbital rotations (WMK, SO-SCI): AH_Core with the orbital Hessian-vector
!> product Orb_HVec and the step length max|x|; the diagonal preconditioner
!> is the exact Hessian diagonal at U = 1
subroutine AH_Davidson(nOrbT,nP,Lp,Lq,Uc,Atc,Gc,Trst,dR,XMx,nQN,QY,QW,QRY,QRW,IsA,nIter)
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
  integer(kind=iwp) :: ii, nB
  real(kind=wp) :: RNrm
  real(kind=wp), allocatable :: gv(:), Hd(:), x(:)
  integer(kind=iwp), parameter :: MaxSub = 40
  call mma_allocate(gv,nP,Label='gv')
  call mma_allocate(Hd,nP,Label='Hd')
  call mma_allocate(x,nP,Label='x')
  do ii=1,nP
    gv(ii) = Gc(Lp(ii),Lq(ii))
  end do
  ! the context of Orb_HVec
  Orb_Mixed = present(IsA)
  call mma_allocate(Orb_Lp,nP,Label='Orb_Lp')
  call mma_allocate(Orb_Lq,nP,Label='Orb_Lq')
  call mma_allocate(Orb_IsA,nOrbT,nOrbT,Label='Orb_IsA')
  call mma_allocate(Orb_Uc,nOrbT,nOrbT,Label='Orb_Uc')
  call mma_allocate(Orb_Atc,nOrbT,nOrbT,Label='Orb_Atc')
  call mma_allocate(Orb_QY,nP,max(1,nQN),Label='Orb_QY')
  call mma_allocate(Orb_QW,nP,max(1,nQN),Label='Orb_QW')
  call mma_allocate(Orb_QRY,max(1,nQN),Label='Orb_QRY')
  call mma_allocate(Orb_QRW,max(1,nQN),Label='Orb_QRW')
  call mma_allocate(Orb_Rv,nOrbT,nOrbT,Label='Orb_Rv')
  call mma_allocate(Orb_HR,nOrbT,nOrbT,Label='Orb_HR')
  Orb_Lp(:) = Lp(:)
  Orb_Lq(:) = Lq(:)
  if (Orb_Mixed) then
    Orb_IsA(:,:) = IsA(:,:)
    call Orb_Precond(nP,Lp,Lq,IsA,Hd)
  else
    Orb_Uc(:,:) = Uc(:,:)
    Orb_Atc(:,:) = Atc(:,:)
    call SO_Hess_Diag(nP,Lp,Lq,Hd)
  end if
  Orb_nQN = nQN
  if (nQN > 0) then
    Orb_QY(:,1:nQN) = QY(:,:)
    Orb_QW(:,1:nQN) = QW(:,:)
    Orb_QRY(1:nQN) = QRY(:)
    Orb_QRW(1:nQN) = QRW(:)
  end if
  call AH_Core(nP,MaxSub,gv,Hd,Trst,Orb_HVec,Max_Abs_Len,x,nB,RNrm)
  dR(:,:) = Zero
  XMx = Zero
  if (nB > 0) then
    XMx = maxval(abs(x))
    do ii=1,nP
      dR(Lp(ii),Lq(ii)) = x(ii)
      dR(Lq(ii),Lp(ii)) = -x(ii)
    end do
  end if
  if (present(nIter)) nIter = nB
  call mma_deallocate(gv)
  call mma_deallocate(Hd)
  call mma_deallocate(x)
  call mma_deallocate(Orb_Lp)
  call mma_deallocate(Orb_Lq)
  call mma_deallocate(Orb_IsA)
  call mma_deallocate(Orb_Uc)
  call mma_deallocate(Orb_Atc)
  call mma_deallocate(Orb_QY)
  call mma_deallocate(Orb_QW)
  call mma_deallocate(Orb_QRY)
  call mma_deallocate(Orb_QRW)
  call mma_deallocate(Orb_Rv)
  call mma_deallocate(Orb_HR)
end subroutine AH_Davidson

!> Preconditioner of the SO-SCI step: the exact Hessian diagonal for the
!> rotations with an active orbital (IsA), the super-CI model one otherwise
subroutine Orb_Precond(nP,Lp,Lq,IsA,Hd)
  integer(kind=iwp), intent(in) :: nP, Lp(nP), Lq(nP)
  logical(kind=iwp), intent(in) :: IsA(nOrbT,nOrbT)
  real(kind=wp), intent(out) :: Hd(nP)
  integer(kind=iwp) :: ii
  real(kind=wp), allocatable :: HdE(:)
  call SO_Hess_Diag(nP,Lp,Lq,Hd)
  call mma_allocate(HdE,nP,Label='AH_HdE')
  call SO_Hess_Diag_Eff(nP,Lp,Lq,HdE)
  do ii=1,nP
    if (.not. IsA(Lp(ii),Lq(ii))) Hd(ii) = HdE(ii)
  end do
  call mma_deallocate(HdE)
end subroutine Orb_Precond

!> The orbital Hessian (or BFGS model) times b, on the parameter vector of
!> AH_Davidson (context Orb_*, set there)
subroutine Orb_HVec(b,sv)
  real(kind=wp), intent(in) :: b(:)
  real(kind=wp), intent(out) :: sv(:)
  integer(kind=iwp) :: m
  Orb_Rv(:,:) = Zero
  do m=1,size(b,kind=iwp)
    Orb_Rv(Orb_Lp(m),Orb_Lq(m)) = b(m)
    Orb_Rv(Orb_Lq(m),Orb_Lp(m)) = -b(m)
  end do
  if (Orb_Mixed) then
    call SO_HessVec_Mixed(Orb_IsA,Orb_Rv,Orb_HR)
  else
    call SO_HessVec_T(Orb_Uc,Orb_Atc,Orb_Rv,Orb_HR)
  end if
  do m=1,size(b,kind=iwp)
    sv(m) = Orb_HR(Orb_Lp(m),Orb_Lq(m))
  end do
  do m=1,Orb_nQN
    sv(:) = sv(:)+Orb_QY(:,m)*(dot_product(Orb_QY(:,m),b)/Orb_QRY(m))-Orb_QW(:,m)*(dot_product(Orb_QW(:,m),b)/Orb_QRW(m))
  end do
end subroutine Orb_HVec

!> Step length of the orbital steps: the largest element
function Max_Abs_Len(x) result(XLen)
  real(kind=wp), intent(in) :: x(:)
  real(kind=wp) :: XLen
  XLen = maxval(abs(x))
end function Max_Abs_Len

!> Davidson solution of the damped augmented-Hessian problem (KKW-I Eq. 33)
!>   ( 0      lam g^T ) ( v0 )       ( v0 )
!>   ( lam g  H       ) ( v  ) = mu  ( v  ),   x = v / (lam v0),
!> i.e. g + (H - mu) x = 0, with lam >= 1 chosen by bisection (in the
!> subspace) so that XLen(x) <= Trst, on a parameter vector of length n.
!> HVec(b,s): s = H b (Hessian-vector product); XLen(x): the step length the
!> trust radius limits; Project (optional): applied to every new subspace
!> vector (a constraint on the parameters, e.g. CI updates orthogonal to the
!> states). Hd: diagonal preconditioner. Up to MaxSub subspace vectors;
!> converged when |g + (H - mu) x| < max(1e-2 |g|, 1e-10). Out: x, Hx
!> (optional; = H x in the subspace, no extra product), nB (subspace
!> vectors used, 0 if |g| < 1e-14: x = 0), RNrm (final residual norm).
!> The procedures passed are module procedures (no internal procedures as
!> actual arguments).
subroutine AH_Core(n,MaxSub,gv,Hd,Trst,HVec,XLen,x,nB,RNrm,Hx,Project)
  integer(kind=iwp), intent(in) :: n, MaxSub
  real(kind=wp), intent(in) :: gv(n), Hd(n), Trst
  procedure(AH_HVec_I) :: HVec
  procedure(AH_Len_I) :: XLen
  real(kind=wp), intent(out) :: x(n), RNrm
  integer(kind=iwp), intent(out) :: nB
  real(kind=wp), intent(out), optional :: Hx(n)
  procedure(AH_Project_I), optional :: Project
  integer(kind=iwp) :: iBis, ii, iIt, jj
  real(kind=wp) :: Den, Gnrm, Hi, Lam, Lo, Mu, Tol, v0
  real(kind=wp), allocatable :: BS(:,:), Bv(:,:), c(:), gB(:), r(:), Sv(:,:)
  x(:) = Zero
  RNrm = Zero
  nB = 0
  if (present(Hx)) Hx(:) = Zero
  Gnrm = sqrt(dot_product(gv,gv))
  if (Gnrm < 1.0e-14_wp) return
  call mma_allocate(Bv,n,MaxSub,Label='Bv')
  call mma_allocate(Sv,n,MaxSub,Label='Sv')
  call mma_allocate(r,n,Label='r')
  call mma_allocate(c,MaxSub,Label='c')
  ! subspace products gB(a) = g.b_a and BS(a,b) = b_a.(H b_b), each formed once
  ! when its vector arrives (Sub_Solve runs many times per vector: bisection)
  call mma_allocate(gB,MaxSub,Label='gB')
  call mma_allocate(BS,MaxSub,MaxSub,Label='BS')
  Tol = max(1.0e-2_wp*Gnrm,1.0e-10_wp)
  ! first vector: preconditioned gradient
  do ii=1,n
    Bv(ii,1) = -gv(ii)/max(abs(Hd(ii)),1.0e-2_wp)
  end do
  if (present(Project)) call Project(Bv(:,1))
  Bv(:,1) = Bv(:,1)/sqrt(dot_product(Bv(:,1),Bv(:,1)))
  Lam = One
  do iIt=1,MaxSub
    nB = nB+1
    call HVec(Bv(:,nB),Sv(:,nB))
    gB(nB) = dot_product(gv,Bv(:,nB))
    do jj=1,nB
      BS(jj,nB) = dot_product(Bv(:,jj),Sv(:,nB))
      BS(nB,jj) = dot_product(Bv(:,nB),Sv(:,jj))
    end do
    ! damping: lam = 1, or bisection so that XLen(x) = Trst
    call Sub_Solve(One,x,Mu,c)
    Lam = One
    if (XLen(x) > Trst) then
      Lo = One
      Hi = Two
      do iBis=1,60
        call Sub_Solve(Hi,x,Mu,c)
        if (XLen(x) <= Trst) exit
        Lo = Hi
        Hi = Two*Hi
      end do
      do iBis=1,50
        Lam = Half*(Lo+Hi)
        call Sub_Solve(Lam,x,Mu,c)
        if (XLen(x) > Trst) then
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
    if ((RNrm < Tol) .or. (nB == min(MaxSub,n))) exit
    ! new vector: preconditioned residual, orthonormalized (twice)
    do ii=1,n
      Den = Hd(ii)-Mu
      if (abs(Den) < 1.0e-2_wp) Den = sign(1.0e-2_wp,Den)
      Bv(ii,nB+1) = -r(ii)/Den
    end do
    if (present(Project)) call Project(Bv(:,nB+1))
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
  if (present(Hx)) then
    do jj=1,nB
      Hx(:) = Hx(:)+c(jj)*Sv(:,jj)
    end do
  end if
  if (Dbg_Print) write(u6,'(1X,A,I4,A,ES10.2,A,F8.3)') 'WMK AH Davidson: its',nB,'  |res|',RNrm,'  lambda',Lam
  call mma_deallocate(Bv)
  call mma_deallocate(Sv)
  call mma_deallocate(r)
  call mma_deallocate(c)
  call mma_deallocate(gB)
  call mma_deallocate(BS)

  contains

  !> lowest eigenvector of the damped AH matrix in the subspace; the
  !> step x (full space), mu, and the subspace coefficients cc of x
  subroutine Sub_Solve(Lm,xx,Mu_,cc)
    real(kind=wp), intent(in) :: Lm
    real(kind=wp), intent(out) :: xx(n), Mu_, cc(MaxSub)
    integer(kind=iwp) :: a, b, info, iSel
    real(kind=wp) :: Big, w0
    real(kind=wp), allocatable :: Ev(:), M(:,:), Wk(:)
    call mma_allocate(M,nB+1,nB+1,Label='M')
    call mma_allocate(Ev,nB+1,Label='Ev')
    call mma_allocate(Wk,3*(nB+1),Label='Wk')
    M(:,:) = Zero
    do a=1,nB
      M(1,a+1) = Lm*gB(a)
      M(a+1,1) = M(1,a+1)
      do b=1,nB
        M(a+1,b+1) = Half*(BS(a,b)+BS(b,a))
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

end subroutine AH_Core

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
  class(WMK_Step_t), intent(inout) :: this
  real(kind=wp), intent(inout) :: CMO(nTot2), OCC(nTot), P(NACPR2), FI(nTot1), FA(nTot1)
  real(kind=wp), intent(in) :: D(NACPAR), PA(NACPR2), D1A(nTot2)
  real(kind=wp), intent(out) :: THMAX
  integer(kind=iwp), intent(in) :: IFINAL
  integer(kind=iwp) :: i, j, nIt, nPar, nQ
  real(kind=wp) :: E0, gx, xHx, XMax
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
  call Rotation_List(nPar,Pp,Pq,IsA)

  ! trust radius from the previous step: actual against predicted change
  ! the energy of the current orbitals and CI (the dense SO_Energy needs all integrals)
  E0 = ECAS
  call Trust_Update(this,E0,'SOSCI')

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

!> At the switch to second-order steps with the one-step method requested:
!> whether it applies (OS_Supported) and its arrays fit into the memory
!> (MaxDbl reals: the SO-SCI quantities, the AH subspace of 2 MaxSub_OS
!> vectors of the orbital rotations and nRoots CI vectors, and the CI arrays
!> of SO_OneStep); if not, SO-SCI steps instead, with one line
subroutine OneStep_Check(this,MaxDbl)
  class(WMK_Step_t), intent(inout) :: this
  integer(kind=iwp), intent(in) :: MaxDbl
  integer(kind=iwp) :: nC, nNeed
  character(len=80) :: Why
  integer(kind=iwp), parameter :: MB = 1024**2  ! bytes per MB
  if (.not. OS_Supported(Why)) then
    write(u6,'(6X,2A)') 'One-step steps not possible: ',trim(Why)
    write(u6,'(6X,A)') 'SO-SCI steps instead'
    this%OS_Unsupported = .true.
    this%Method = SO_SOSCI
    return
  end if
  nC = Solver_CI_Length()
  nNeed = SO_Memory_Need(.true.)+2*MaxSub_OS*(nTot2+nRoots*nC)+8*lRoots*nC
  if (nNeed > MaxDbl) then
    write(u6,'(6X,A,I0,A,I0,A)') 'One-step steps need ',nNeed*RtoB/MB,' MB, available ',MaxDbl*RtoB/MB, &
                                 ' MB (MOLCAS_MEM): SO-SCI steps instead'
    this%OS_Mem_Locked = .true.
    this%Method = SO_SOSCI
    return
  end if
  write(u6,'(6X,A)') 'One-step (coupled orbital-CI) steps from here: ROT includes the largest CI step |dc_I|,'
  write(u6,'(6X,A)') 'BLB the largest CI residual |g_CI,I| (2-norms)'
end subroutine OneStep_Check

!> The non-redundant rotations p > q in a fixed order (Pp, Pq, nPar of them)
!> and the mask IsA of those with an active orbital (SO-SCI, one-step)
subroutine Rotation_List(nPar,Pp,Pq,IsA)
  integer(kind=iwp), intent(out) :: nPar
  integer(kind=iwp), allocatable, intent(out) :: Pp(:), Pq(:)
  logical(kind=iwp), allocatable, intent(out) :: IsA(:,:)
  integer(kind=iwp) :: p_, q_
  nPar = 0
  do p_=1,nOrbT
    do q_=1,p_-1
      if (SO_Is_Rotation(p_,q_)) nPar = nPar+1
    end do
  end do
  call mma_allocate(Pp,nPar,Label='SO_Pp')
  call mma_allocate(Pq,nPar,Label='SO_Pq')
  call mma_allocate(IsA,nOrbT,nOrbT,Label='SO_IsA')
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
end subroutine Rotation_List

!> Trust radius from the previous step: actual against predicted change of
!> the energy E0 of this macro iteration (SO-SCI, one-step)
subroutine Trust_Update(this,E0,Tag)
  class(WMK_Step_t), intent(inout) :: this
  real(kind=wp), intent(in) :: E0
  character(len=*), intent(in) :: Tag
  real(kind=wp) :: Ratio
  if (.not. this%Have_Prev) return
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
  if (Dbg_Print) write(u6,'(1X,2A,F10.4,A,F8.4)') Tag,': actual/predicted energy change',Ratio,'  trust radius',this%Trust
end subroutine Trust_Update

!> One step of the fully coupled one-step method (Kreplin, Knowles, Werner,
!> JCP 150, 194106 (2019), Sec. IV; SO_OneStep for the expansion): at the
!> orbitals and CI vectors of this macro iteration one augmented-Hessian step
!> (AH_Core) in the orbital rotations R and the CI updates dc_I of the
!> averaged states together, with the trust radius on max(max|R|, max_I
!> |dc_I|) (2-norms of the dc_I). Hessian: all blocks exact (OS_HessVec; H_oo
!> by SO_HessVec_Fock: the compact integrals and two Fock builds per product,
!> so Cholesky/RI is needed, OS_Supported); no L-BFGS. The mixed H_oo of
!> SO-SCI is too soft for the inactive-secondary rotations here (one-step
!> converges linearly and needs more iterations than TWOStep). The step and the
!> predicted energy use the same Hessian. New orbitals C exp(R); new CI
!> vectors c_I + dc_I, orthonormalized in root order and stored as the start
!> vectors of the next CI step (CSF coefficients relative to the new
!> orbitals: the parametrization exp(R)|c + dc> of SO_OneStep). THMAX
!> (ROT) and CBLBM (BLB) also cover the CI: max_I |dc_I| and max_I |g_CI,I|.
!> SXCTL is called first for the bookkeeping and the guard, as in SO-SCI;
!> the CI vectors are read before (SXCTL rotates them on JOBIPH).
!> Arguments as for WMK_Second_Order.
subroutine OneStep_Second_Order(this,CMO,OCC,D,P,PA,FI,FA,D1A,THMAX,IFINAL)
  class(WMK_Step_t), intent(inout) :: this
  real(kind=wp), intent(inout) :: CMO(nTot2), OCC(nTot), P(NACPR2), FI(nTot1), FA(nTot1)
  real(kind=wp), intent(in) :: D(NACPAR), PA(NACPR2), D1A(nTot2)
  real(kind=wp), intent(out) :: THMAX
  integer(kind=iwp), intent(in) :: IFINAL
  integer(kind=iwp) :: i, iOff, jS, k, n, nIt, nPar, nSig0
  real(kind=wp) :: dcMax, E0, gCI, gx, RNrm, xHx, XLen
  logical(kind=iwp) :: Ok
  integer(kind=iwp), allocatable :: Pp(:), Pq(:)
  real(kind=wp), allocatable :: C0(:), cn(:,:), Dp(:), FI0(:), G(:,:), gc(:,:), gv(:), Hd(:), HdCI(:), Hxv(:), Pcur(:), Rm(:,:), &
                                Wm(:,:), xv(:)
  logical(kind=iwp), allocatable :: IsA(:,:)

  nSig0 = CI_Tim_Calls(CI_Tim_HPsi)
  ! the orbitals, densities and CI vectors of this macro iteration (before
  ! SXCTL, which reorders P and rotates the CI vectors on JOBIPH)
  call mma_allocate(C0,nTot2,Label='OS_C0')
  call mma_allocate(Dp,NACPAR,Label='OS_D')
  call mma_allocate(Pcur,NACPR2,Label='OS_P')
  call mma_allocate(FI0,nTot1,Label='OS_FI')
  C0(:) = CMO(:)
  Dp(:) = D(:)
  Pcur(:) = P(:)
  FI0(:) = FI(:)  ! AO basis (after TRACTL2); SXCTL changes FI
  call OS_Setup(Problem%h1,Problem%g2,Ok)
  if (.not. Ok) call SysAbendMsg('OneStep_Second_Order','no CI vectors or sigma vectors','although OS_Supported allowed the step')
  call SXCTL(CMO,OCC,D,P,PA,FI,FA,D1A,THMAX,IFINAL)
  if (.not. allocated(this%CMO_SX)) call mma_allocate(this%CMO_SX,nTot2,Label='WMK_CMOX')
  this%CMO_SX(:) = CMO(:)

  call SO_Dense_Setup(Dp,Pcur)
  call SO_Orbitals(C0,FI0)
  call SO_Build_Eff()
  call Rotation_List(nPar,Pp,Pq,IsA)

  ! the energy of this iteration (the averaged one of the c_I) and the trust radius
  E0 = sum(Wt(:)*ESt(:))
  call Trust_Update(this,E0,'ONESTEP')

  ! the averaged states and the coupled parameter vector (R, dc_1, ..., dc_nAv)
  OSc_nAv = count(Wt(:) /= Zero,kind=iwp)
  OSc_nPar = nPar
  n = nPar+OSc_nAv*nCI
  call mma_allocate(OSc_Av,OSc_nAv,Label='OSc_Av')
  call mma_allocate(OSc_Pp,nPar,Label='OSc_Pp')
  call mma_allocate(OSc_Pq,nPar,Label='OSc_Pq')
  call mma_allocate(OSc_Rm,nOrbT,nOrbT,Label='OSc_Rm')
  call mma_allocate(OSc_HR,nOrbT,nOrbT,Label='OSc_HR')
  call mma_allocate(OSc_dc,nCI,lRoots,Label='OSc_dc')
  call mma_allocate(OSc_Hdc,nCI,lRoots,Label='OSc_Hdc')
  OSc_Pp(:) = Pp(:)
  OSc_Pq(:) = Pq(:)
  k = 0
  do jS=1,lRoots
    if (Wt(jS) == Zero) cycle
    k = k+1
    OSc_Av(k) = jS
  end do

  ! gradient and preconditioner: the SO-SCI orbital diagonal, 2 w_I (H_kk - E_I)
  call mma_allocate(G,nOrbT,nOrbT,Label='OS_G')
  call mma_allocate(gc,nCI,lRoots,Label='OS_gc')
  call mma_allocate(gv,n,Label='OS_gv')
  call mma_allocate(Hd,n,Label='OS_Hd')
  call mma_allocate(xv,n,Label='OS_xv')
  call mma_allocate(Hxv,n,Label='OS_Hxv')
  call mma_allocate(HdCI,nCI,Label='OS_HdCI')
  call SO_Gradient(G)
  call OS_CI_Gradient(gc)
  do i=1,nPar
    gv(i) = G(Pp(i),Pq(i))
  end do
  call Orb_Precond(nPar,Pp,Pq,IsA,Hd)
  if (.not. Solver_CI_HDiag(Problem%h1,Problem%g2,HdCI)) &
    call SysAbendMsg('OneStep_Second_Order','no CI diagonal','although OS_Supported allowed the step')
  gCI = Zero
  do k=1,OSc_nAv
    jS = OSc_Av(k)
    iOff = nPar+(k-1)*nCI
    gv(iOff+1:iOff+nCI) = gc(:,jS)
    Hd(iOff+1:iOff+nCI) = Two*Wt(jS)*(HdCI(:)-ESt(jS))
    gCI = max(gCI,sqrt(dot_product(gc(:,jS),gc(:,jS))))
  end do

  call AH_Core(n,MaxSub_OS,gv,Hd,this%Trust,OS_Flat_HVec,OS_Flat_Len,xv,nIt,RNrm,Hx=Hxv,Project=OS_Flat_Project)
  gx = dot_product(gv,xv)
  xHx = dot_product(xv,Hxv)
  XLen = OS_Flat_Len(xv)
  this%E_Prev = E0
  this%E_Pred = E0+gx+Half*xHx
  this%Have_Prev = .true.
  this%At_Boundary = (XLen >= Bound_Frac*this%Trust)

  ! new orbitals C0 exp(R)
  call mma_allocate(Rm,nOrbT,nOrbT,Label='OS_Rm')
  call mma_allocate(Wm,nOrbT,nOrbT,Label='OS_Wm')
  Rm(:,:) = Zero
  do i=1,nPar
    Rm(Pp(i),Pq(i)) = xv(i)
    Rm(Pq(i),Pp(i)) = -xv(i)
  end do
  call Mat_Expm(nOrbT,Rm,Wm)
  call Apply_Rotation(nOrbT,C0,Wm,CMO,THMAX)
  ! new CI vectors c_I + dc_I, orthonormalized in root order (the averaged
  ! states are the lowest ones), as the start vectors of the next CI step
  call mma_allocate(cn,nCI,lRoots,Label='OS_cn')
  cn(:,:) = Cv(:,:)
  dcMax = Zero
  do k=1,OSc_nAv
    jS = OSc_Av(k)
    iOff = nPar+(k-1)*nCI
    cn(:,jS) = cn(:,jS)+xv(iOff+1:iOff+nCI)
    dcMax = max(dcMax,sqrt(dot_product(xv(iOff+1:iOff+nCI),xv(iOff+1:iOff+nCI))))
  end do
  do jS=1,lRoots
    do i=1,jS-1
      cn(:,jS) = cn(:,jS)-dot_product(cn(:,i),cn(:,jS))*cn(:,i)
    end do
    cn(:,jS) = cn(:,jS)/sqrt(dot_product(cn(:,jS),cn(:,jS)))
    if (.not. Solver_Put_CI(jS,cn(:,jS))) &
      call SysAbendMsg('OneStep_Second_Order','the CI vectors could not be stored','although OS_Supported allowed the step')
  end do
  ! ROT and BLB of the iteration table also cover the CI part
  if (dcMax > THMAX) then
    THMAX = dcMax
    ROTMAX = dcMax
  end if
  if (gCI > abs(CBLBM)) CBLBM = gCI
  if (Dbg_Print) write(u6,'(1X,A,F20.10,A,ES11.3,A,2ES10.2,A,I4,A,I0)') 'ONESTEP: E',E0,'  predicted change',gx+Half*xHx, &
    '  max|g_CI|, max|dc|',gCI,dcMax,'  AH its',nIt,'  sigma vectors',CI_Tim_Calls(CI_Tim_HPsi)-nSig0
  ! the iteration table: one-step, AH iterations in the SX column
  ITERSX = nIt
  QNSTEP = '1S'
  QNUPDT = ' NO'
  TMIN = Zero
  call OS_Free()
  call SO_Dense_Free()
  call mma_deallocate(OSc_Av)
  call mma_deallocate(OSc_Pp)
  call mma_deallocate(OSc_Pq)
  call mma_deallocate(OSc_Rm)
  call mma_deallocate(OSc_HR)
  call mma_deallocate(OSc_dc)
  call mma_deallocate(OSc_Hdc)
  call mma_deallocate(C0)
  call mma_deallocate(Dp)
  call mma_deallocate(Pcur)
  call mma_deallocate(FI0)
  call mma_deallocate(Pp)
  call mma_deallocate(Pq)
  call mma_deallocate(IsA)
  call mma_deallocate(G)
  call mma_deallocate(gc)
  call mma_deallocate(gv)
  call mma_deallocate(Hd)
  call mma_deallocate(xv)
  call mma_deallocate(Hxv)
  call mma_deallocate(HdCI)
  call mma_deallocate(Rm)
  call mma_deallocate(Wm)
  call mma_deallocate(cn)

end subroutine OneStep_Second_Order

!> Unpacks the coupled parameter vector of the one-step step into OSc_Rm
!> (antisymmetric) and OSc_dc (zero for the states that are not averaged)
subroutine OS_Unpack(v)
  real(kind=wp), intent(in) :: v(:)
  integer(kind=iwp) :: iOff, k, m
  OSc_Rm(:,:) = Zero
  do m=1,OSc_nPar
    OSc_Rm(OSc_Pp(m),OSc_Pq(m)) = v(m)
    OSc_Rm(OSc_Pq(m),OSc_Pp(m)) = -v(m)
  end do
  OSc_dc(:,:) = Zero
  do k=1,OSc_nAv
    iOff = OSc_nPar+(k-1)*nCI
    OSc_dc(:,OSc_Av(k)) = v(iOff+1:iOff+nCI)
  end do
end subroutine OS_Unpack

!> The coupled Hessian (OS_HessVec, exact H_oo) times b, on the parameter
!> vector of the one-step step
subroutine OS_Flat_HVec(b,sv)
  real(kind=wp), intent(in) :: b(:)
  real(kind=wp), intent(out) :: sv(:)
  integer(kind=iwp) :: iOff, k, m
  call OS_Unpack(b)
  call OS_HessVec(OSc_Rm,OSc_dc,OSc_HR,OSc_Hdc,Fock=.true.)
  do m=1,OSc_nPar
    sv(m) = OSc_HR(OSc_Pp(m),OSc_Pq(m))
  end do
  do k=1,OSc_nAv
    iOff = OSc_nPar+(k-1)*nCI
    sv(iOff+1:iOff+nCI) = OSc_Hdc(:,OSc_Av(k))
  end do
end subroutine OS_Flat_HVec

!> Step length of the one-step step: max(max|R|, max_I |dc_I|) (2-norms)
function OS_Flat_Len(x) result(XLen)
  real(kind=wp), intent(in) :: x(:)
  real(kind=wp) :: XLen
  integer(kind=iwp) :: iOff, k
  XLen = Zero
  if (OSc_nPar > 0) XLen = maxval(abs(x(1:OSc_nPar)))
  do k=1,OSc_nAv
    iOff = OSc_nPar+(k-1)*nCI
    XLen = max(XLen,sqrt(dot_product(x(iOff+1:iOff+nCI),x(iOff+1:iOff+nCI))))
  end do
end function OS_Flat_Len

!> The CI parts of a new subspace vector made orthogonal to the averaged
!> states (OS_Project), the orbital part unchanged
subroutine OS_Flat_Project(v)
  real(kind=wp), intent(inout) :: v(:)
  integer(kind=iwp) :: iOff, k
  OSc_dc(:,:) = Zero
  do k=1,OSc_nAv
    iOff = OSc_nPar+(k-1)*nCI
    OSc_dc(:,OSc_Av(k)) = v(iOff+1:iOff+nCI)
  end do
  call OS_Project(OSc_dc)
  do k=1,OSc_nAv
    iOff = OSc_nPar+(k-1)*nCI
    v(iOff+1:iOff+nCI) = OSc_dc(:,OSc_Av(k))
  end do
end subroutine OS_Flat_Project

!> Y = exp(X) for an antisymmetric, irrep-blocked X (n = nOrbT of SO_Dense),
!> by the Taylor series (nTaylor terms; |X| is limited by the trust radii)
subroutine Mat_Expm(n,X,Y)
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
  use rasscf_files, only: JOBIPH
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
