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
! Copyright (C) 2019, Thomas J. Duignan                                *
!               2021, Rulin Feng                                       *
!               2026, Roland Lindh                                     *
!***********************************************************************

subroutine Get_U2C(iSym,np,nc,U2C)
!***********************************************************************
!                                                                      *
! Object: the primitive to contracted transformation matrix of irrep   *
!         iSym (1-based), such that a matrix A in the primitive basis  *
!         of irreps iSym and jSym is contracted as                     *
!                                                                      *
!           A_c = U2C(iSym)^T A U2C(jSym)                              *
!                                                                      *
!         np: number of primitive functions of the irrep               *
!         nc: number of contracted functions of the irrep              *
!                                                                      *
!     Author: Roland Lindh, Dept. of Chemistry - Angstrom,             *
!             Uppsala University, Sweden, 2026                         *
!***********************************************************************

use Basis_Info, only: nrBas, rCof
use Symmetry_Info, only: nIrrep
use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Zero
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: iSym, np, nc
real(kind=wp), intent(out) :: U2C(np,nc)
integer(kind=iwp) :: iCon, iPrim, k0, kCon, nrBasTot
integer(kind=iwp), allocatable :: icaddr(:), mcaddr(:), numb(:), numc(:)

nrBasTot = sum(nrBas(1:nIrrep))
call mma_allocate(icaddr,nrBasTot,label='icaddr')
call mma_allocate(mcaddr,nrBasTot,label='mcaddr')
call mma_allocate(numb,nrBasTot,label='numb')
call mma_allocate(numc,nrBasTot,label='numc')
call Get_Cont_Info(nrBasTot,icaddr,mcaddr,numb,numc)

k0 = sum(nrBas(1:iSym-1))
U2C(:,:) = Zero
do iCon=1,nc
  kCon = k0+iCon
  do iPrim=1,numb(kCon)
    U2C(mcaddr(kCon)-1+iPrim,iCon) = rCof(icaddr(kCon)+iPrim)
  end do
end do

call mma_deallocate(icaddr)
call mma_deallocate(mcaddr)
call mma_deallocate(numb)
call mma_deallocate(numc)

end subroutine Get_U2C
