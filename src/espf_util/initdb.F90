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
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: nMult, natom, nAtQM, nGrdPt, IsMM(natom), iGrdTyp
real(kind=wp), intent(in) :: Cord(3,natom), Grid(3,nGrdPt), T(nMult,nGrdPt), TT(nMult,nMult), TTT(nGrdPt,nMult), &
                             Ext(MxExtPotComp,natom)
real(kind=wp), intent(out) :: DB(nGrdPt,3,nAtQM)
type(Alloc4DArray_Type), intent(in) :: DGrid

! CalcDT processes the grid points and the QM atoms in blocks, so no
! full-size temporary is needed here anymore; it fills DB block by block.

call CalcDT(nMult,nGrdPt,natom,nAtQM,IsMM,Cord,Grid,T,TT,TTT,Ext,DB,iGrdTyp,DGrid)

end subroutine InitDB
