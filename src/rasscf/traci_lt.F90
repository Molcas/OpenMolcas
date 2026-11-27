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

module TRACI_LT_Mod

implicit none
private

public :: TRACI_LT

contains

!> The transformation matrix LT of the CI vector (TRACI) for the rotation
!> CMOMO of the active orbitals (NAC x NAC, nonzero only in the symmetry
!> blocks): the symmetry blocks are extracted and factorized by PAMTMT.
subroutine TRACI_LT(CMOMO,LT)

  use Orbital_Spaces, only: nSym, NASH
  use rasscf_global, only: NAC
  use stdalloc, only: mma_allocate, mma_deallocate
  use Constants, only: Zero
  use Definitions, only: wp, iwp

  implicit none
  real(kind=wp), intent(in) :: CMOMO(NAC**2)
  real(kind=wp), intent(out) :: LT(NAC**2)
  integer(kind=iwp) :: I, IADR, ICOL, IOFF, IROW, ISM, J
  real(kind=wp), allocatable :: TransMat(:)

! The input transformation matrix, CMOMO is over the full basis but it
! has non-zero values just in the block-diagonal sections. Here we
! remove those blocks.

! MO-MO transformation matrix :
  call mma_allocate(TransMat,NAC**2,Label='TransMat')
  TransMat(:) = Zero
  IOFF = 1
  ICOL = 1
  do ISM=1,nSym
    if (NASH(ISM) == 0) cycle
    IROW = ICOL
    do I=1,NASH(ISM)
      IADR = (ICOL-1)*NAC+IROW
      do J=1,NASH(ISM)
        TransMat(IOFF+NASH(ISM)*(J-1)+I-1) = CMOMO(IADR+J-1)
      end do
      ICOL = ICOL+1
    end do
    IOFF = IOFF+NASH(ISM)**2
  end do

! T matrix used for the transformation, for each symmetry separately
  LT(:) = Zero
  IOFF = 1
  do ISM=1,nSym
    if (NASH(ISM) > 0) call PAMTMT(TransMat(IOFF),LT(IOFF),NASH(ISM))
    IOFF = IOFF+NASH(ISM)**2
  end do

  call mma_deallocate(TransMat)

end subroutine TRACI_LT

end module TRACI_LT_Mod
