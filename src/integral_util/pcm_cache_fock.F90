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
!  PCM_Cache_Fock
!
!> @brief
!>   Add the PCM operator of the charges \p Q to \p F, with the cached
!>   tessera integrals where they are available.
!>
!> @details
!> F = F + sum_t Q(t) column(t): the tesserae 1..nPCM_Cache from the
!> columns of PCM_Cache (in tessera order), the others with one
!> charge-weighted PCMInt pass, as without the cache. With
!> nPCM_Cache = 0 this is exactly the computation without the cache.
!>
!> @param[in]     nh1 Length of the totally symmetric block
!> @param[in]     Q   Charges on the tesserae
!> @param[in,out] F   Operator (totally symmetric block)
!***********************************************************************

subroutine PCM_Cache_Fock(nh1,Q,F)

use PCM_arrays, only: C_Tessera, nPCM_Cache, nTiles, PCM_Cache, PCMTess, Q_Tessera
use rctfld_module, only: nTs
use Basis_Info, only: nBas
use Symmetry_Info, only: iChBas, nIrrep
use Integral_Interfaces, only: int_kernel, int_mem, OneEl_Integrals
use BLAS_wrappers, only: daxpy_
use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Zero, One
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: nh1
real(kind=wp), intent(in) :: Q(nTs)
real(kind=wp), intent(inout) :: F(nh1)
integer(kind=iwp) :: ip(1), iTile, n_Int
real(kind=wp) :: Origin(3)
real(kind=wp), allocatable :: Integrals(:)
integer(kind=iwp), parameter :: lOper = 255
procedure(int_kernel) :: PCMInt
procedure(int_mem) :: NaMem
integer(kind=iwp), external :: n2Tri

do iTile=1,nPCM_Cache
  call daxpy_(nh1,Q(iTile),PCM_Cache(:,iTile),1,F,1)
end do
if (nPCM_Cache < nTs) then
  nTiles = nTs-nPCM_Cache
  call mma_allocate(C_Tessera,3,nTiles,Label='C_Tessera')
  call mma_allocate(Q_Tessera,nTiles,Label='Q_Tessera')
  C_Tessera(:,:) = PCMTess(1:3,nPCM_Cache+1:nTs)
  Q_Tessera(:) = Q(nPCM_Cache+1:nTs)
  Origin(:) = Zero

  call OneEl_Integrals(PCMInt,NaMem,'<Q|V>   ',ip,[lOper],1,Origin,0,One,[iChBas(1)],Integrals)
  n_Int = n2Tri(lOper)
  call CmpInt(Integrals(ip(1)),n_Int,nBas,nIrrep,lOper)
  F(1:n_Int) = F(1:n_Int)+Integrals(ip(1):ip(1)+n_Int-1)

  call mma_deallocate(Integrals)
  call mma_deallocate(Q_Tessera)
  call mma_deallocate(C_Tessera)
end if

end subroutine PCM_Cache_Fock
