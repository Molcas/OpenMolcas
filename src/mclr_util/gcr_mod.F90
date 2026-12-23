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
! Copyright (C) 2026, Yoshio Nishimoto                                 *
!***********************************************************************
!
! (Right-preconditioned) Generalized Conjugate Residual (GCR) method, truncated to the last nGCR directions
! Strictly speaking, this is Orthomin(m) with m = nGCR, whereas GCR(m) is the restarted version.
!
! Ref: Vinsome, P. K. W. Proc. Fourth Symposium on Reservoir Simulation, Society of Petroleum Engineers of AIME, 1976, 149-159.
!      Eisenstat, S. C.; Elman, H. C.; Schultz, M. H. SIAM J. Numer. Anal. 1983, 20, 345-357.
!      Abe, K.; Zhang, S.-L. Trans. Jpn. Soc. Ind. Appl. Math. 2006, 16, 385-398.
! The algorithm corresponds to Algorithm 1 in the third ref (Japanese literature),
! but with A*K-1 instead of A for the preconditioning.
!
! GCR does not assume the electronic Hessian is symmetric, and requires one Hessian product per iteration.
! However, it is intended to be used with PCM (it does not improve the convergence in vacuum).
! The previous vectors are distributed over the processes. The actual calculation is done in gcr_x.F90.

module gcr_mod

use stdalloc, only: mma_allocate, mma_deallocate
use Definitions, only: wp, iwp

implicit none
private

! Activate the GCR method
logical(kind=iwp) :: GCR = .false.

! Number of previous directions kept (keyword NGCR)
integer(kind=iwp) :: nGCR = 5

! iSta, iEnd : rows of the vectors stored on this process
integer(kind=iwp) :: iEnd, iSta
! Pold : previous directions p (orbital, CI, and internal state rotations)
! APold : their Hessian products A*p, orthonormal
real(kind=wp), allocatable :: APold(:,:), Pold(:,:)

public :: APold, GCR, GCR_final, GCR_init, iEnd, iSta, nGCR, Pold

contains

!-----------------------------------------------------------------------

subroutine GCR_init(nVec)

  integer(kind=iwp), intent(in) :: nVec

  call Par_Range(nVec,iSta,iEnd)
  call mma_allocate(Pold,iEnd-iSta+1,nGCR,Label='Pold')
  call mma_allocate(APold,iEnd-iSta+1,nGCR,Label='APold')

end subroutine GCR_init

!-----------------------------------------------------------------------

subroutine GCR_final()

  call mma_deallocate(Pold)
  call mma_deallocate(APold)

end subroutine GCR_final

end module gcr_mod
