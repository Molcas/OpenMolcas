!***********************************************************************
! This file is part of OpenMolcas.                                     *
!                                                                      *
! OpenMolcas is free software; you can redistribute it and/or modify   *
! it under the terms of the GNU Lesser General Public License, v. 2.1. *
! OpenMolcas is distributed in the hope that it will be useful, but it *
! is provided "as is" and without any express or implied warranties.   *
! For more details see the full text of the license in the file        *
! LICENSE or in <http://www.gnu.org/licenses/>.                        *
!***********************************************************************

subroutine InitDB(nMult,natom,nAtQM,nGrdPt,Cord,Grid,T,TT,TTT,Ext,DB,IsMM,iGrdTyp,DGrid)
! Compute DB = d(ExtPot[TtT^-1]Tt)/dq

use espf_global, only: MxExtPotComp
use Data_Structures, only: Alloc4DArray_Type
use stdalloc, only: mma_allocate, mma_deallocate
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: nMult, natom, nAtQM, nGrdPt, IsMM(natom), iGrdTyp
real(kind=wp), intent(in) :: Cord(3,natom), Grid(3,nGrdPt), T(nMult,nGrdPt), TT(nMult,nMult), TTT(nGrdPt,nMult), &
                             Ext(MxExtPotComp,natom)
real(kind=wp), intent(out) :: DB(nGrdPt,3,nAtQM)
type(Alloc4DArray_Type), intent(in) :: DGrid
real(kind=wp), allocatable :: DTT(:,:,:,:)

! DTT = d(TtT) is the only full-size temporary. CalcDT processes the grid
! points in blocks, so DT and DTTT are never stored at full size, and it
! calls CalcDB block by block to accumulate DB = dTTT*V_ext + TTT*dV_ext.

call mma_allocate(DTT,nMult,nMult,3,nAtQM,label='DTT')
call CalcDT(nMult,nGrdPt,natom,nAtQM,IsMM,Cord,Grid,T,TT,TTT,Ext,DB,DTT,iGrdTyp,DGrid)
call mma_deallocate(DTT)

end subroutine InitDB
