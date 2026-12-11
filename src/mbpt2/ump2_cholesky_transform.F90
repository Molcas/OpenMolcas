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

module UMP2_Cholesky_Transform

use linalg_mod, only: mult
use UMP2_Global, only: CAlpha, CBeta, nBas, nFro, nOA, nOB, nOccA, nOccB, nOrb, nVA, nVB
use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Zero
use Definitions, only: wp, iwp

implicit none
private

public :: UMP2_Transform_AO_Batch

contains

subroutine UMP2_Transform_AO_Batch(LAO,La,Lb)

  ! Transform a common batch of fully unpacked AO Cholesky vectors.
  !
  ! Input:
  !   LAO(mu,nu,P)
  !
  ! Outputs:
  !   La(a,i,P): alpha virtual, alpha occupied, vector
  !   Lb(b,j,P): beta  virtual, beta  occupied, vector
  !
  ! Required integral convention:
  !
  !   (mu nu | rho sigma)
  !       = sum_P LAO(mu,nu,P)*LAO(rho,sigma,P)
  !
  ! LAO must contain actual symmetric AO matrix elements.
  ! Reduced-pair storage and any normalization factors must already
  ! have been resolved by the OpenMolcas vector reader.
  !
  ! The same vector batch and ordering are used for both spins.
  ! Frozen occupied orbitals are excluded from the transformation.
  !
  ! This transformation is intentionally rank-local. In MPI-v2 each
  ! rank transforms only its locally owned AO Cholesky vectors into its
  ! assigned global P slice. The driver subsequently uses GADGOp to
  ! assemble the complete transformed vector set on every rank before
  ! UMP2_Energy distributes excitation pairs across ranks.
  !
  ! The caller allocates La and Lb before calling this routine.
  ! A module interface is required because the arrays are assumed-shape.

  real(kind=wp), intent(in) :: LAO(:,:,:)
  real(kind=wp), intent(out) :: La(:,:,:), Lb(:,:,:)
  integer(kind=iwp) :: iVec, nVec, nWork
  real(kind=wp), allocatable :: Work(:,:)

  La(:,:,:) = Zero
  Lb(:,:,:) = Zero

  nVec = size(LAO,3,kind=iwp)

  ! An empty batch has no transformation work.

  if (nVec == 0) return

  nWork = max(1,nOA,nOB)
  call mma_allocate(Work,nBas,nWork,Label='UMP2 AO MO work')

  do iVec=1,nVec

    ! Alpha:
    !
    ! Work(mu,i) = sum_nu LAO(mu,nu,P)*CAlpha(nu,i)
    !
    ! Dimensions:
    !
    !   LAO                 : nBas x nBas
    !   CAlpha(occupied)    : nBas x nOA
    !   Work                : nBas x nOA
    !
    ! La(a,i,P) = sum_mu CAlpha(mu,a)*Work(mu,i)
    !
    ! Dimensions:
    !
    !   transpose(CAlpha virtual) : nVA x nBas
    !   Work                      : nBas x nOA
    !   La                        : nVA x nOA

    if ((nOA > 0) .and. (nVA > 0)) then

      call mult(LAO(:,:,iVec),CAlpha(:,nFro+1:nOccA),Work(:,1:nOA))

      call mult(CAlpha(:,nOccA+1:nOrb),Work(:,1:nOA),La(:,:,iVec),transpA=.true.)

    end if

    ! Beta:
    !
    ! The occupied/virtual boundary is independent of alpha.
    !
    ! Work(mu,j) = sum_nu LAO(mu,nu,P)*CBeta(nu,j)
    !
    ! Lb(b,j,P) = sum_mu CBeta(mu,b)*Work(mu,j)

    if ((nOB > 0) .and. (nVB > 0)) then

      call mult(LAO(:,:,iVec),CBeta(:,nFro+1:nOccB),Work(:,1:nOB))

      call mult(CBeta(:,nOccB+1:nOrb),Work(:,1:nOB),Lb(:,:,iVec),transpA=.true.)

    end if

  end do

  call mma_deallocate(Work)

end subroutine UMP2_Transform_AO_Batch

end module UMP2_Cholesky_Transform
