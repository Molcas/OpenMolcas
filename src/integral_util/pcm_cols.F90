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
!  PCM_Cols
!
!> @brief
!>   Tessera columns of one batch: the PCM integrals of each tessera alone.
!>
!> @details
!> Column k of \p Cols is the totally symmetric block (length \p nh1) of
!> the PCM integrals of tessera (iBat-1)*nBatch_PCM+k with unit charge,
!> i.e. what DrvPCM's charge-weighted PCMInt pass gives for that tessera
!> alone. All columns of the batch come from one OneEl_Integrals call
!> (PCMInt with nComp = nTiles = nB), so the setup cost of the shell-pair
!> loop is paid once per batch.
!>
!> @param[in]  iBat Batch number
!> @param[in]  nh1  Length of the totally symmetric block
!> @param[in]  nB   Number of tesserae in the batch
!> @param[out] Cols Columns of the batch
!***********************************************************************

subroutine PCM_Cols(iBat,nh1,nB,Cols)

use PCM_arrays, only: C_Tessera, nBatch_PCM, nTiles, PCMTess, Q_Tessera
use Basis_Info, only: nBas
use Symmetry_Info, only: iChBas, nIrrep
use Integral_Interfaces, only: int_kernel, int_mem, OneEl_Integrals
use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Zero, One
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: iBat, nh1, nB
real(kind=wp), intent(out) :: Cols(nh1,nB)
integer(kind=iwp) :: i0, k, n_Int
integer(kind=iwp), allocatable :: ip(:), kOper(:), lOper(:)
real(kind=wp), allocatable :: Integrals(:), Origin(:,:)
procedure(int_kernel) :: PCMInt
procedure(int_mem) :: NaMem
integer(kind=iwp), external :: n2Tri

i0 = (iBat-1)*nBatch_PCM
call mma_allocate(C_Tessera,3,nB,Label='C_Tessera')
call mma_allocate(Q_Tessera,nB,Label='Q_Tessera')
call mma_allocate(ip,nB,Label='ip')
call mma_allocate(lOper,nB,Label='lOper')
call mma_allocate(kOper,nB,Label='kOper')
call mma_allocate(Origin,3,nB,Label='Origin')
nTiles = nB
C_Tessera(:,:) = PCMTess(1:3,i0+1:i0+nB)
Q_Tessera(:) = One
lOper(:) = 255
kOper(:) = iChBas(1)
Origin(:,:) = Zero

call OneEl_Integrals(PCMInt,NaMem,'<Q|V>   ',ip,lOper,nB,Origin,0,One,kOper,Integrals)
do k=1,nB
  n_Int = n2Tri(lOper(k))
  call CmpInt(Integrals(ip(k)),n_Int,nBas,nIrrep,lOper(k))
  Cols(:,k) = Integrals(ip(k):ip(k)+nh1-1)
end do

call mma_deallocate(Integrals)
call mma_deallocate(Origin)
call mma_deallocate(kOper)
call mma_deallocate(lOper)
call mma_deallocate(ip)
call mma_deallocate(Q_Tessera)
call mma_deallocate(C_Tessera)

end subroutine PCM_Cols
