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
! Copyright (C) 2026, Arta Safari                                      *
!***********************************************************************

subroutine Get_FockVir(CMOVir,EVir,nBas,nVir,FockV)
! Purpose: covariant AO representation of the Fock operator restricted to
!          the virtual space spanned by the (pseudo)canonical orbitals
!          CMOVir with orbital energies EVir:  FockV = S C e C^T S.

use Localisation_globals, only: Ovlp
use BLAS_wrappers, only: dgemm_
use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Zero, One
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: nBas, nVir
real(kind=wp), intent(in) :: CMOVir(nBas,nVir), EVir(nVir)
real(kind=wp), intent(out) :: FockV(nBas,nBas)
integer(kind=iwp) :: k
real(kind=wp), allocatable :: SC(:,:), SCe(:,:)

call mma_allocate(SC,nBas,nVir,label='SC')
call mma_allocate(SCe,nBas,nVir,label='SCe')
call DGEMM_('N','N',nBas,nVir,nBas,One,Ovlp,nBas,CMOVir,nBas,Zero,SC,nBas)
do k=1,nVir
  SCe(:,k) = SC(:,k)*EVir(k)
end do
call DGEMM_('N','T',nBas,nBas,nVir,One,SCe,nBas,SC,nBas,Zero,FockV,nBas)
call mma_deallocate(SCe)
call mma_deallocate(SC)

end subroutine Get_FockVir
