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

module EDA_Data

use stdalloc, only: mma_allocate, mma_deallocate
use Definitions, only: iwp

implicit none
private

integer(kind=iwp) :: EDA_nFrag = 0
character(len=8) :: EDA_FragBasis = 'OWN', EDA_RefMethod = 'AUTO'
integer(kind=iwp), allocatable :: EDA_Charge(:), EDA_Mult(:), EDA_nAtom(:)

public :: EDA_Allocate_Fragments, EDA_Charge, EDA_FragBasis, EDA_Free_Data, EDA_Mult, EDA_nAtom, EDA_nFrag, EDA_RefMethod, &
          EDA_Reset_Input

contains

subroutine EDA_Reset_Input()

  call EDA_Free_Data()

  EDA_nFrag = 0
  EDA_RefMethod = 'AUTO'
  EDA_FragBasis = 'OWN'

end subroutine EDA_Reset_Input

subroutine EDA_Allocate_Fragments(nFrag,ierr)

  integer(kind=iwp), intent(in) :: nFrag
  integer(kind=iwp), intent(out) :: ierr

  ierr = 1
  if (nFrag < 1) return

  call EDA_Free_Data()

  call mma_allocate(EDA_nAtom,nFrag,label='EDA_nAtom')
  call mma_allocate(EDA_Charge,nFrag,label='EDA_Charge')
  call mma_allocate(EDA_Mult,nFrag,label='EDA_Mult')

  EDA_nAtom(:) = 0
  EDA_Charge(:) = 0
  EDA_Mult(:) = 1
  ierr = 0

end subroutine EDA_Allocate_Fragments

subroutine EDA_Free_Data()

  call mma_deallocate(EDA_nAtom,safe='*')
  call mma_deallocate(EDA_Charge,safe='*')
  call mma_deallocate(EDA_Mult,safe='*')

end subroutine EDA_Free_Data

end module EDA_Data
