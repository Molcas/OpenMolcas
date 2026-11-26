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
! Copyright (C) Naoki Nakatani                                         *
!               2026, Roland Lindh                                     *
!***********************************************************************
!  DMRG_Ext_Solver
!
!> @brief
!>   The external file-based DMRG/SHCI codes Block, CheMPS2 and Dice as an
!>   RDM_CI_solver_t (formerly DMRGCtl).
!>
!> @details
!> Which code runs is decided at run time by as_solver ('block',
!> 'chemps2' or 'dice', see ::Select_DMRG_Solver); any of them may be
!> compiled in. The first DMRG run of a RASSCF calculation starts from
!> scratch (IRst = 0), later ones restart from the previous run (IRst = 1).
!>
!> The overlap between the wave functions of different macro iterations
!> is not available for these codes, so the reaction-field root is not
!> followed.
!***********************************************************************

#include "macros.fh"

module DMRG_Ext_Solver

use RDM_CI_Solver, only: RDM_CI_solver_t
use Definitions, only: wp, iwp

implicit none
private

type, extends(RDM_CI_solver_t) :: DMRG_Ext_solver_t
contains
  procedure :: solve => Ext_Solve
  procedure :: state_rdms => Ext_State_RDMs
  procedure :: rf_state_rdms => Ext_RF_State_RDMs
  procedure :: follows_rf_root => Ext_Follows_RF_Root
end type DMRG_Ext_solver_t

interface DMRG_Ext_solver_t
  module procedure :: New_DMRG_Ext_Solver
end interface DMRG_Ext_solver_t

! Has the external code already run in this RASSCF calculation?
logical(kind=iwp) :: Has_Run = .false.

public :: DMRG_Ext_solver_t

contains

function New_DMRG_Ext_Solver() result(res)
  type(DMRG_Ext_solver_t) :: res
  Has_Run = .false.
end function New_DMRG_Ext_Solver

subroutine Ext_Solve(this,IFINAL,TUVX,Skipped)
  use active_space_solver_cfg, only: as_solver
  use wadr, only: FMO
  use rasscf_global, only: DFTFOCK, KSDFT, NAC, NACPR2, nFint
  use stdalloc, only: mma_allocate, mma_deallocate
  use Constants, only: Zero
  class(DMRG_Ext_solver_t), intent(in) :: this
  integer(kind=iwp), intent(in) :: IFINAL
  real(kind=wp), intent(inout) :: TUVX(*)
  logical(kind=iwp), intent(out) :: Skipped
  integer(kind=iwp) :: IRst
  real(kind=wp), allocatable :: TmpPUVX(:), TmpTUVX(:)

  Skipped = .false.
  IRst = merge(1,0,Has_Run)
  if ((KSDFT(1:3) /= 'SCF') .and. (DFTFOCK(1:4) == 'DIFF') .and. (nac /= 0)) then
    call mma_allocate(TmpPUVX,nFint,Label='TmpPUVX')
    call mma_allocate(TmpTUVX,NACPR2,Label='TmpTUVX')
    TmpTUVX(:) = Zero
    call Get_dArray('DFT_TwoEl',TmpPUVX,nFint)
    call Get_TUVX(TmpPUVX,TmpTUVX)
    TmpTUVX(:) = TmpTUVX(:)+TUVX(1:NACPR2)
    call Run_Backend(TmpTUVX)
    call mma_deallocate(TmpTUVX)
    call mma_deallocate(TmpPUVX)
  else
    call Run_Backend(TUVX)
  end if
  Has_Run = .true.

contains

  subroutine Run_Backend(TUVX_Used)
    real(kind=wp), intent(inout) :: TUVX_Used(*)
    select case (as_solver)
      case ('block')
        call BlockCtl(FMO,TUVX_Used,IFINAL,IRst)
      case ('chemps2')
        call Chemps2Ctl(FMO,TUVX_Used,IFINAL,IRst)
      case ('dice')
        call DiceCtl(FMO,TUVX_Used,IFINAL,IRst)
      case default
        call SysAbendMsg('DMRG_Ext_Solver','no external DMRG/SHCI code selected',as_solver)
    end select
  end subroutine Run_Backend

  unused_var(this)
end subroutine Ext_Solve

!> Load the density matrices of root jRoot written by the external code
subroutine Ext_State_RDMs(this,jRoot,D,DS,P,PA)
  use active_space_solver_cfg, only: as_solver
  use rasscf_global, only: NAC
  use stdalloc, only: mma_allocate, mma_deallocate
  class(DMRG_Ext_solver_t), intent(in) :: this
  integer(kind=iwp), intent(in) :: jRoot
  real(kind=wp), intent(inout) :: D(*), DS(*), P(*), PA(*)
  integer(kind=iwp) :: kRoot
  real(kind=wp), allocatable :: Pscr(:)

  if (NAC < 1) return
  kRoot = jRoot
  call mma_allocate(Pscr,NAC**4,Label='Pscr')
  select case (as_solver)
    case ('block')
      call block_densi_rasscf(kRoot,D,DS,P,PA,Pscr)
    case ('chemps2')
      call chemps2_densi_rasscf(kRoot,D,DS,P,PA,Pscr)
    case ('dice')
      call dice_densi_rasscf(kRoot,D,DS,P,PA,Pscr)
    case default
      call SysAbendMsg('DMRG_Ext_Solver','no external DMRG/SHCI code selected',as_solver)
  end select
  call mma_deallocate(Pscr)
  unused_var(this)
end subroutine Ext_State_RDMs

!> Densities of the reaction-field root from the previous run
subroutine Ext_RF_State_RDMs(this,jRoot,D,DS,P,PA)
  use CI_Input, only: NACTEL
  class(DMRG_Ext_solver_t), intent(in) :: this
  integer(kind=iwp), intent(in) :: jRoot
  real(kind=wp), intent(inout) :: D(*), DS(*), P(*), PA(*)
  ! NN.14 NOTE: IFCAS must be 0 for DMRG-CASSCF, so no CISX here
  if (NACTEL > 0) call this%state_rdms(jRoot,D,DS,P,PA)
end subroutine Ext_RF_State_RDMs

function Ext_Follows_RF_Root(this) result(Follows)
  class(DMRG_Ext_solver_t), intent(in) :: this
  logical(kind=iwp) :: Follows
  ! NN.14 FIXME: The overlap b/w the DMRG wave of different macro
  !       iterations hasn't yet been implemented.
  Follows = .false.
  unused_var(this)
end function Ext_Follows_RF_Root

end module DMRG_Ext_Solver
