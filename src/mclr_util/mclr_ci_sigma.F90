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

!> S = H C through CI_Lib_Sigma with the integrals of MCLR: Int1 as for
!> MCLR_CI_Ints; Int2 over the active orbitals, already in the layout of
!> CI_Lib_Sigma (the full triangle, or for Square the square pair index).

subroutine MCLR_CI_Sigma(iOpSpin,iCSym,iSSym,Square,Have_2_el,nInt1,Int1,nInt2,Int2,nC,C,nS,S)

use CI_Lib_Core, only: CI_Lib_Sigma
use Symmetry_Info, only: Mul
use Orbital_Spaces, only: nAsh, nSym
use Index_Functions, only: nTri_Elem
use stdalloc, only: mma_allocate, mma_deallocate
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: iOpSpin, iCSym, iSSym, nInt1, nInt2, nC, nS
logical(kind=iwp), intent(in) :: Square, Have_2_el
real(kind=wp), intent(in) :: Int1(nInt1), Int2(nInt2), C(nC)
real(kind=wp), intent(out) :: S(nS)
integer(kind=iwp) :: nA, nTU, nTUVX
real(kind=wp), allocatable :: TU(:)
integer(kind=iwp), parameter :: iState = 1

nA = sum(nAsh(1:nSym))
if (Square) then
  nTU = nA**2
  nTUVX = nTri_Elem(nA**2)
else
  nTU = nTri_Elem(nA)
  nTUVX = nTri_Elem(nTU)
end if
if (.not. Have_2_el) nTUVX = 1
if (nInt2 < nTUVX) call Abend()
nTU = max(1,nTU)

call mma_allocate(TU,nTU,Label='TU')
call MCLR_CI_Ints(Mul(iCSym,iSSym),Square,nInt1,Int1,nTU,TU)
call CI_Lib_Sigma(iState,iOpSpin,iCSym,iSSym,Square,Have_2_el,nTU,TU,nTUVX,Int2(1:nTUVX),nC,C,nS,S)
call mma_deallocate(TU)

end subroutine MCLR_CI_Sigma
