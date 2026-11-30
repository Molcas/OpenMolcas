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
!  Block_Solver
!
!> @brief
!>   The Block DMRG code (S. Sharma, G. K.-L. Chan) behind the AS_Solver
!>   interface.
!>
!> @details
!> Options (RGINput / DMRGSettings, "key = value"):
!>   max_bond_dimension  number of renormalized states m (required)
!>   3rdm                true: also the 3-RDM at the end (for DMRG-cu4-CASPT2)
!> The initial occupations come from HFOCcupation/SOCC of the MCSCF input.
!***********************************************************************

#include "macros.fh"

module Block_Solver

use AS_Solver, only: AS_Get_Option, AS_Info_t, AS_Is_True, AS_Line_Len, AS_Problem_t, AS_Solver_t, AS_Unknown_Options
use Block_Data, only: Do3RDM, HFOCC, iOrbTyp, ISPIN, lRoots, MxDMRG, NAC, NACPAR, NACPR2, NACTEL, NASH, NRS2T, NSYM, ROTMAX, &
                      STSYM, THRE
use Index_Functions, only: nTri_Elem
use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Zero
use Definitions, only: wp, iwp, u6

implicit none
private

type, extends(AS_Solver_t) :: Block_Solver_t
  logical(kind=iwp) :: Has_Run = .false.
contains
  procedure :: setup => Block_Setup
  procedure :: solve => Block_Solve
  procedure :: state_rdms => Block_State_RDMs
  procedure :: label => Block_Label
  procedure :: print_settings => Block_Print_Settings
  procedure :: finalize => Block_Finalize
end type Block_Solver_t

public :: Block_Solver_t

contains

subroutine Block_Setup(this,Problem,Options,iRc)
  class(Block_Solver_t), intent(inout) :: this
  type(AS_Problem_t), intent(in) :: Problem
  character(len=*), intent(in) :: Options(:)
  integer(kind=iwp), intent(out) :: iRc
  integer(kind=iwp) :: i, io
  logical(kind=iwp) :: Found
  character(len=AS_Line_Len) :: Opt_Val

  iRc = 0
  this%Has_Run = .false.
  NSYM = Problem%nIrrep
  NASH(:) = Problem%nOrb_Irrep(:)
  NAC = Problem%nOrb
  NRS2T = NAC
  NACPAR = nTri_Elem(NAC)
  NACPR2 = nTri_Elem(NACPAR)
  NACTEL = Problem%nElec
  ISPIN = Problem%Spin2+1
  STSYM = Problem%Irrep
  lRoots = Problem%nStates
  THRE = Problem%E_Thr

  if (AS_Unknown_Options(Options,['max_bond_dimension','3rdm              '],'Block') > 0) iRc = 1
  call AS_Get_Option(Options,'max_bond_dimension',Opt_Val,Found)
  MxDMRG = 0
  if (Found) read(Opt_Val,*,iostat=io) MxDMRG
  if ((.not. Found) .or. (MxDMRG <= 0)) then
    write(u6,'(1X,A)') 'Block: the option max_bond_dimension (a positive integer) is required'
    iRc = 1
  end if
  call AS_Get_Option(Options,'3rdm',Opt_Val,Found)
  Do3RDM = Found .and. AS_Is_True(Opt_Val)

  call mma_deallocate(HFOCC,safe='*')
  call mma_allocate(HFOCC,max(NAC,1),Label='HFOCC')
  HFOCC(:) = 0
  if (allocated(Problem%Guess_Occ)) then
    do i=1,NAC
      select case (Problem%Guess_Occ(i,1))
        case ('2')
          HFOCC(i) = 2
        case ('1','u','U','d','D')
          HFOCC(i) = 1
      end select
    end do
  end if
end subroutine Block_Setup

subroutine Block_Solve(this,Problem,Energy,Info)
  use Block_Interface, only: BlockCtl
  class(Block_Solver_t), intent(inout) :: this
  type(AS_Problem_t), intent(in) :: Problem
  real(kind=wp), intent(out) :: Energy(:)
  type(AS_Info_t), intent(out) :: Info
  real(kind=wp), allocatable :: g2(:), h1(:)

  ROTMAX = Problem%Max_Rotation
  iOrbTyp = merge(2,0,Problem%Canonical)
  call Block_Energy_Alloc()
  ! BlockCtl may scale the integrals in place
  call mma_allocate(h1,size(Problem%h1),Label='Block_h1')
  call mma_allocate(g2,size(Problem%g2),Label='Block_g2')
  h1(:) = Problem%h1(:)
  g2(:) = Problem%g2(:)
  call BlockCtl(h1,g2,Problem%Stage,merge(1,0,this%Has_Run))
  call mma_deallocate(h1)
  call mma_deallocate(g2)
  this%Has_Run = .true.
  call Block_Energy_Get(Energy)
  Info%nMicro = 0
  Info%Summary = ''
end subroutine Block_Solve

subroutine Block_State_RDMs(this,iState,D,DS,P,PA)
  use Block_Interface, only: BLOCK_DENSI_RASSCF
  class(Block_Solver_t), intent(inout) :: this
  integer(kind=iwp), intent(in) :: iState
  real(kind=wp), intent(inout) :: D(:), DS(:), P(:), PA(:)
  integer(kind=iwp) :: jRoot
  real(kind=wp), allocatable :: Pscr(:)
  if ((NAC < 1) .or. (NACTEL < 1)) return
  jRoot = iState
  call mma_allocate(Pscr,NAC**4,Label='Pscr')
  call block_densi_rasscf(jRoot,D,DS,P,PA,Pscr)
  call mma_deallocate(Pscr)
  unused_var(this)
end subroutine Block_State_RDMs

function Block_Label(this) result(Label)
  class(Block_Solver_t), intent(in) :: this
  character(len=8) :: Label
  Label = 'DMRG'
  unused_var(this)
end function Block_Label

subroutine Block_Print_Settings(this,Lu,Problem)
  class(Block_Solver_t), intent(in) :: this
  integer(kind=iwp), intent(in) :: Lu
  type(AS_Problem_t), intent(in) :: Problem
  character(len=3) :: SNAC
  write(Lu,'(6X,A)') 'Block DMRG specifications:'
  write(Lu,'(6X,A)') '--------------------------'
  write(Lu,'(6X,A,T45,I6)') 'Number of renormalized basis',MxDMRG
  write(Lu,'(6X,A,T45,I6)') 'Number of root(s) required',Problem%nStates
  write(Lu,'(6X,A,T45,L6)') 'Calculate 3-RDM',Do3RDM
  write(SNAC,'(I3)') max(NAC,1)
  write(Lu,'(6X,A,T45,'//trim(adjustl(SNAC))//'I2)') 'Occupation guess',HFOCC(1:NAC)
  write(Lu,*)
  unused_var(this)
end subroutine Block_Print_Settings

!> Free the module arrays of Block_Data
subroutine Block_Finalize(this,Problem)
  class(Block_Solver_t), intent(inout) :: this
  type(AS_Problem_t), intent(in) :: Problem
  call mma_deallocate(HFOCC,safe='*')
  call Block_Energy_Free()
  unused_var(this)
  unused_var(Problem)
end subroutine Block_Finalize

!> (Re)allocate the root energies of Block_Data (zero)
subroutine Block_Energy_Alloc()
  use Block_Data, only: Energy
  call mma_deallocate(Energy,safe='*')
  call mma_allocate(Energy,lRoots,Label='Block_Energy')
  Energy(:) = Zero
end subroutine Block_Energy_Alloc

!> The root energies of the last BlockCtl call
subroutine Block_Energy_Get(E)
  use Block_Data, only: Energy
  real(kind=wp), intent(inout) :: E(:)
  E(1:lRoots) = Energy(1:lRoots)
end subroutine Block_Energy_Get

!> Free the root energies of Block_Data
subroutine Block_Energy_Free()
  use Block_Data, only: Energy
  call mma_deallocate(Energy,safe='*')
end subroutine Block_Energy_Free

end module Block_Solver
