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
!  PCM_Cache_Pot
!
!> @brief
!>   Electronic potential on the tesserae, with the cached tessera
!>   integrals where they are available.
!>
!> @details
!> For the tesserae 1..nPCM_Cache, V(t) = D . column(t) with the columns
!> of PCM_Cache. The other tesserae are done by Drv1_PCM directly, as
!> without the cache (cached tesserae skipped with FactOp = 0). With
!> nPCM_Cache = 0 this is exactly the computation without the cache.
!>
!> @param[in]     nh1    Length of the totally symmetric block
!> @param[in]     D      Density matrix (totally symmetric block)
!> @param[in,out] V_Tile Potential on the tesserae; row 2 (electronic)
!>                       is computed
!***********************************************************************

subroutine PCM_Cache_Pot(nh1,D,V_Tile)

use PCM_arrays, only: nPCM_Cache, PCM_Cache, PCMTess
use rctfld_module, only: nTs
use BLAS_wrappers, only: ddot_
use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Zero, One
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: nh1
real(kind=wp), intent(in) :: D(nh1)
real(kind=wp), intent(inout) :: V_Tile(2,nTs)
integer(kind=iwp) :: iTile
integer(kind=iwp), allocatable :: lOper2(:)
real(kind=wp), allocatable :: FactOp(:)

if (nPCM_Cache < nTs) then
  call mma_allocate(FactOp,nTs,Label='FactOp')
  call mma_allocate(lOper2,nTs,Label='lOper2')
  FactOp(1:nPCM_Cache) = Zero
  FactOp(nPCM_Cache+1:nTs) = One
  lOper2(:) = 255

  call Drv1_PCM(FactOp,nTs,D,nh1,PCMTess,lOper2,V_Tile,0)

  call mma_deallocate(lOper2)
  call mma_deallocate(FactOp)
end if
do iTile=1,nPCM_Cache
  V_Tile(2,iTile) = ddot_(nh1,D,1,PCM_Cache(:,iTile),1)
end do

end subroutine PCM_Cache_Pot
