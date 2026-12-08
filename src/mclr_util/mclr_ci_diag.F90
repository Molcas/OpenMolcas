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

!> The CSF diagonal of symmetry iSym (CI_Lib_Diag, Mode as there) with the
!> integrals of MCLR (Int1 as for MCLR_CI_Ints, Int2 the active triangle)

subroutine MCLR_CI_Diag(Mode,iSym,nInt1,Int1,nInt2,Int2,ECore,n,Diag)

use CI_Lib_Core, only: CI_Lib_Diag
use Orbital_Spaces, only: nAsh, nSym
use Index_Functions, only: nTri_Elem
use stdalloc, only: mma_allocate, mma_deallocate
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: Mode, iSym, nInt1, nInt2, n
real(kind=wp), intent(in) :: Int1(nInt1), Int2(nInt2), ECore
real(kind=wp), intent(out) :: Diag(n)
integer(kind=iwp) :: nTU, nTUVX
real(kind=wp), allocatable :: TU(:)
integer(kind=iwp), parameter :: iState = 1

nTU = max(1,nTri_Elem(sum(nAsh(1:nSym))))
nTUVX = nTri_Elem(nTri_Elem(sum(nAsh(1:nSym))))
if (nInt2 < nTUVX) call Abend()
nTUVX = max(1,nTUVX)
call mma_allocate(TU,nTU,Label='TU')
call MCLR_CI_Ints(1,.false.,nInt1,Int1,nTU,TU)
call CI_Lib_Diag(iState,Mode,iSym,nTU,TU,nTUVX,Int2(1:nTUVX),ECore,n,Diag)
call mma_deallocate(TU)

end subroutine MCLR_CI_Diag
