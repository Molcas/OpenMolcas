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
!  PCM_Cache_Setup
!
!> @brief
!>   Set up the cache of the PCM tessera integrals for DrvPCM.
!>
!> @details
!> The PCM integrals of the tesserae do not depend on the density, so
!> DrvPCM keeps them (PCM_Cache in PCM_arrays) until Free_RctFld instead
!> of forming them twice per call. The cache holds whole batches of
!> nBatch_PCM tesserae (PCM_Cols), as many as fit, with the scratch of
!> one batch, in Frac_PCM_Cache of the largest free block. DrvPCM does
!> the other tesserae directly (PCM_Cache_Pot, PCM_Cache_Fock); with no
!> batch cached, DrvPCM computes as without the cache.
!>
!> Forming the columns costs about 2.6 charge-weighted passes, so the
!> cache is built only at call nCall_PCM_Cache of DrvPCM in a module run:
!> modules with fewer calls compute as without it. The cache is built
!> again if \p nh1 or the tesserae changed. One line is printed when it
!> is built. Only if not all tesserae fit, the check label PCM_CACHE is
!> written: 1 if some are cached, 0 if none.
!>
!> @param[in] nh1 Length of the totally symmetric block
!***********************************************************************

subroutine PCM_Cache_Setup(nh1)

use PCM_arrays, only: Frac_PCM_Cache, iPCM_Cache, nBatch_PCM, nCall_PCM, nCall_PCM_Cache, nh1_PCM_Cache, nPCM_Cache, PCM_Cache, &
                      PCMTess, PCMTess_Cache
use rctfld_module, only: nTs
use iSD_data, only: iSD
use Basis_Info, only: Shells
use Symmetry_Info, only: nIrrep
use Index_Functions, only: nTri_Elem1
use stdalloc, only: mma_allocate, mma_deallocate, mma_maxDBLE
use Constants, only: Zero, One
use Definitions, only: wp, iwp, u6, RtoB

implicit none
integer(kind=iwp), intent(in) :: nh1
integer(kind=iwp) :: i1, iBat, iS, lBudget, lFree, lScr, mx, nB, nBatC, nSkal
real(kind=wp) :: CacheMB, Partial
integer(kind=iwp), external :: n2Tri
#include "pcm_cols_interface.fh"

if (iPCM_Cache /= 0) then
  if (nh1 == nh1_PCM_Cache) then
    if (size(PCMTess_Cache,2,kind=iwp) == nTs) then
      if (all(PCMTess(:,:) == PCMTess_Cache(:,:))) return
    end if
  end if
  ! another basis or cavity: build again
  call mma_deallocate(PCM_Cache,safe='*')
  call mma_deallocate(PCMTess_Cache)
  iPCM_Cache = 0
  nPCM_Cache = 0
else
  nCall_PCM = nCall_PCM+1
  if (nCall_PCM < nCall_PCM_Cache) return
end if

! scratch of one batch: the OneEl_Integrals result and (upper bound) the
! primitive and contracted integrals of the largest valence shell pair
! for all components of the batch (OneEl_Inner)
call Nr_Shells(nSkal)
mx = 1
do iS=1,nSkal
  if (Shells(iSD(0,iS))%Aux) exit
  mx = max(mx,max(iSD(3,iS),iSD(5,iS))*nTri_Elem1(iSD(1,iS)))
end do
nB = min(nBatch_PCM,nTs)
lScr = nB*(n2Tri(255)+4)+4*nB*nIrrep*mx**2
call mma_maxDBLE(lFree)
lBudget = int(Frac_PCM_Cache*real(lFree,kind=wp),kind=iwp)

nBatC = 0
if (lScr < lBudget) nBatC = (lBudget-lScr)/(nh1*nBatch_PCM)
nPCM_Cache = min(nTs,nBatC*nBatch_PCM)
nBatC = (nPCM_Cache+nBatch_PCM-1)/nBatch_PCM
if (nPCM_Cache > 0) then
  call mma_allocate(PCM_Cache,nh1,nPCM_Cache,Label='PCM_Cache')
  do iBat=1,nBatC
    i1 = (iBat-1)*nBatch_PCM+1
    nB = min(nBatch_PCM,nTs-i1+1)
    call PCM_Cols(iBat,nh1,nB,PCM_Cache(:,i1:i1+nB-1))
  end do
end if
iPCM_Cache = 1
nh1_PCM_Cache = nh1
call mma_allocate(PCMTess_Cache,4,nTs,Label='PCMTess_Cache')
PCMTess_Cache(:,:) = PCMTess(:,:)

CacheMB = real(nh1,kind=wp)*real(nPCM_Cache,kind=wp)*real(RtoB,kind=wp)/1024.0_wp**2
write(u6,'(6X,A,I6,A,I6,A,F10.1,A)') 'PCM tessera integrals: ',nPCM_Cache,' of ',nTs,' tesserae cached (',CacheMB, &
                                     ' MB per process).'
if (nPCM_Cache < nTs) then
  if (nPCM_Cache > 0) then
    Partial = One
  else
    Partial = Zero
  end if
  call Add_Info('PCM_CACHE',[Partial],1,0)
end if

end subroutine PCM_Cache_Setup
