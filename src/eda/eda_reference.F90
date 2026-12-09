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
! Copyright (C) 2026, Okan Koeksal                                     *
!***********************************************************************

module EDA_Reference

use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Zero
use Definitions, only: wp, iwp

implicit none
private

type :: EDA_Reference_Type
  integer(kind=iwp) :: nBas = 0
  integer(kind=iwp) :: nOrb = 0
  integer(kind=iwp) :: nOcc = 0
  integer(kind=iwp) :: nAtoms = 0
  real(kind=wp) :: EHF = Zero
  real(kind=wp) :: ETotal = Zero
  logical(kind=iwp) :: HasMP2 = .false.
  character(len=8) :: Method = ''
  real(kind=wp), allocatable :: COcc(:,:)
end type EDA_Reference_Type

public :: Allocate_EDA_Reference_Array, EDA_Free_Reference, EDA_Read_Fragment, EDA_Read_Super, EDA_Reference_Type, &
          Free_EDA_Reference_Array

! Private extensions to mma interfaces

interface mma_Allocate
  module procedure :: edaref_mma_allo_1D, edaref_mma_allo_1D_lim
end interface
interface mma_Deallocate
  module procedure :: edaref_mma_free_1D
end interface

#include "compiler_features.h"

contains

subroutine EDA_Read_Super(Ref,ierr,Message)

  type(EDA_Reference_Type), intent(inout) :: Ref
  integer(kind=iwp), intent(out) :: ierr
  character(len=*), intent(out) :: Message
  integer(kind=iwp) :: nBasA(1), nData, nOccA(1), nOrbA(1), nSym
  logical(kind=iwp) :: Found
  real(kind=wp), allocatable :: CFull(:,:)

  ierr = 1
  Message = 'Unable to read an RHF/MBPT2 reference from RunFile.'

  call EDA_Free_Reference(Ref)

  call Get_iScalar('nSym',nSym)
  if (nSym /= 1) then
    Message = 'EDA currently requires C1 (NoSym) references.'
    return
  end if

  call Get_iArray('nBas',nBasA,1)
  call Get_iArray('nOrb',nOrbA,1)
  call Get_iArray('nIsh',nOccA,1)
  call Get_iScalar('Unique atoms',Ref%nAtoms)
  call Get_cArray('Relax Method',Ref%Method,8)

  Ref%nBas = nBasA(1)
  Ref%nOrb = nOrbA(1)
  Ref%nOcc = nOccA(1)

  if ((Ref%nBas < 1) .or. (Ref%nOrb < Ref%nOcc) .or. (Ref%nOcc < 1)) then
    Message = 'Invalid basis/orbital dimensions in EDA reference RunFile.'
    return
  end if

  if ((Ref%Method(1:7) /= 'RHF-SCF') .and. (Ref%Method(1:5) /= 'MBPT2')) then
    Message = 'EDA currently accepts only RHF-SCF or closed-shell MBPT2 references.'
    return
  end if

  call qpg_dArray('SCF orbitals',Found,nData)
  if (.not. Found) then
    Message = 'SCF orbitals are missing from EDA reference RunFile.'
    return
  end if
  if (nData /= Ref%nBas*Ref%nOrb) then
    Message = 'SCF orbital array size is inconsistent with nBas*nOrb.'
    return
  end if

  call mma_allocate(CFull,Ref%nBas,Ref%nOrb,Label='CFull')
  call mma_allocate(Ref%COcc,Ref%nBas,Ref%nOcc,Label='Ref%COcc')
  call Get_dArray('SCF orbitals',CFull,nData)
  Ref%COcc(:,:) = CFull(:,1:Ref%nOcc)
  call mma_deallocate(CFull)

  call Get_dScalar('SCF energy',Ref%EHF)
  call Get_dScalar('Last energy',Ref%ETotal)
  Ref%HasMP2 = (Ref%Method(1:5) == 'MBPT2')
  if (.not. Ref%HasMP2) Ref%ETotal = Ref%EHF

  ierr = 0
  Message = ''

end subroutine EDA_Read_Super

subroutine EDA_Read_Fragment(iFrag,Ref,ierr,Message)

  integer(kind=iwp), intent(in) :: iFrag
  type(EDA_Reference_Type), intent(inout) :: Ref
  integer(kind=iwp), intent(out) :: ierr
  character(len=*), intent(out) :: Message
  logical(kind=iwp) :: Exists
  character(len=8) :: RunName

  ierr = 1
  Message = ''

  if (iFrag < 1) then
    Message = 'EDA fragment index must be positive.'
    return
  end if

  call Fragment_RunName(iFrag,RunName,ierr)
  if (ierr /= 0) then
    Message = 'Unable to encode the EDA fragment RunFile name.'
    return
  end if

  call f_Inquire(trim(RunName),Exists)
  if (.not. Exists) then
    write(Message,'(A,I0,2A)') 'Missing EDA fragment RunFile ',iFrag,' (alias ',trim(RunName)//').'
    return
  end if

  call NameRun(trim(RunName))
  call EDA_Read_Super(Ref,ierr,Message)
  call NameRun('#Pop')

end subroutine EDA_Read_Fragment

subroutine Fragment_RunName(iFrag,RunName,ierr)

  integer(kind=iwp), intent(in) :: iFrag
  character(len=8), intent(out) :: RunName
  integer(kind=iwp), intent(out) :: ierr
  integer(kind=iwp) :: Digit, Pos, Val
  character(len=*), parameter :: Digts = '0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ'

  RunName = ''
  ierr = 0

  ! Preserve the historical aliases for ordinary fragment counts.
  if (iFrag <= 9) then
    write(RunName,'("EDAFRG",I1)') iFrag
    return
  else if (iFrag <= 999) then
    write(RunName,'("EDAFR",I0)') iFrag
    return
  end if

  ! For larger counts, encode the positive fragment index in base 36.
  ! Six base-36 digits with the two-character prefix "EF" cover more
  ! than two billion fragment indices while keeping an eight-character
  ! RunFile alias.  This is far beyond any physically feasible EDA job.
  Val = iFrag
  RunName(1:2) = 'EF'
  do Pos=8,3,-1
    Digit = int(mod(Val,36),kind=iwp)
    RunName(Pos:Pos) = Digts(Digit+1:Digit+1)
    Val = Val/36
  end do
  if (Val /= 0) ierr = 1

end subroutine Fragment_RunName

subroutine EDA_Free_Reference(Ref)

  type(EDA_Reference_Type), intent(inout) :: Ref

  call mma_deallocate(Ref%COcc,safe='*')
  Ref%nBas = 0
  Ref%nOrb = 0
  Ref%nOcc = 0
  Ref%nAtoms = 0
  Ref%EHF = Zero
  Ref%ETotal = Zero
  Ref%HasMP2 = .false.
  Ref%Method = ''

end subroutine EDA_Free_Reference

subroutine Allocate_EDA_Reference_Array(Array,N,Label)
  type(EDA_Reference_Type), allocatable, intent(inout) :: Array(:)
  integer(kind=iwp), intent(in) :: N
  character(len=*), intent(in) :: Label
# ifdef _GARBLE_
  interface
    subroutine c_null_alloc(A) _BIND_C_
      import :: wp
      real(kind=wp), allocatable :: A(:,:)
    end subroutine c_null_alloc
  end interface
  integer(kind=iwp) :: i
# endif

  call mma_allocate(Array,N,label=Label)
# ifdef _GARBLE_
  ! Garbling corrupts the allocation status of allocatable components, use a hack to reset it
  do i=1,N
    call c_null_alloc(Array(i)%COcc)
  end do
# endif

# include "macros.fh"
  unused_proc(mma_allocate(Array,[0,0]))
end subroutine Allocate_EDA_Reference_Array

subroutine Free_EDA_Reference_Array(Array)
  type(EDA_Reference_Type), allocatable, intent(inout) :: Array(:)
  integer(kind=iwp) :: i
  do i=lbound(Array,1,kind=iwp),ubound(Array,1,kind=iwp)
    call mma_deallocate(Array(i)%COcc,safe='*')
  end do
  call mma_deallocate(Array)
end subroutine Free_EDA_Reference_Array

! Private extensions to mma_interfaces, using preprocessor templates
! (see mma_util/stdalloc.F90)

! Define edaref_mma_allo_1D, edaref_mma_allo_1D_lim, edaref_mma_free_1D
#define _TYPE_ type(EDA_Reference_Type)
#  define _SUBR_NAME_ edaref_mma
#  define _DIMENSIONS_ 1
#  define _DEF_LABEL_ 'edr_mma'
#  include "mma_allo_template.fh"
#  undef _SUBR_NAME_
#  undef _DIMENSIONS_
#  undef _DEF_LABEL_
#undef _TYPE_

end module EDA_Reference
