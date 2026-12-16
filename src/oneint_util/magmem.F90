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

subroutine MAGMem( &
#                 define _CALLING_
#                 include "mem_interface.fh"
                 )
!***********************************************************************
!                                                                      *
! Object: memory requirement (per primitive pair) of MAGInt, the       *
!         hyperfine magnetic integrals. The layout must match the      *
!         partitioning of the work array in MAGInt:                    *
!                                                                      *
!           2                        expanded alpha and beta           *
!           3*nTri(la)*nTri(lb+1)    <a|E|b+1>                         *
!           3*nTri(la)*nTri(lb-1)    <a|E|b-1>   (lb > 0)              *
!           3*nTri(la+1)*nTri(lb)    <a+1|E|b>                         *
!           3*nTri(la-1)*nTri(lb)    <a-1|E|b>   (la > 0)              *
!           18*nTri(la)*nTri(lb)     S and A components                *
!           HRR work space           largest of the four sets          *
!           Rys work space           largest of the four sets          *
!                                                                      *
!     Author: Roland Lindh, Dept. of Chemistry - Angstrom,             *
!             Uppsala University, Sweden, 2026                         *
!***********************************************************************

use Index_Functions, only: nTri3_Elem1, nTri_Elem1
use Definitions, only: iwp

implicit none
#include "mem_interface.fh"
integer(kind=iwp) :: iAnga(4), it, laT(4), lbT(4), MemH, MemR, MemRt, nFlop, nMem
integer(kind=iwp), parameter :: lcd = 3, nComp = 18

laT(:) = [la,la,la+1,la-1]
lbT(:) = [lb+1,lb-1,lb,lb]

! HRR work space, and the largest Rys work space of the four sets

MemH = 0
MemR = 0
do it=1,4
  if ((laT(it) < 0) .or. (lbT(it) < 0)) cycle
  call mHRR(laT(it),lbT(it),nFlop,nMem)
  MemH = max(MemH,lcd*(nTri3_Elem1(laT(it)+lbT(it))-nTri3_Elem1(max(laT(it),lbT(it))-1)),lcd*nMem)
  iAnga(:) = [laT(it),lbT(it),lr,0]
  call MemRys(iAnga,MemRt)
  MemR = max(MemR,MemRt)
end do
nHer = (la+lb+1+lr+2)/2

Mem = 2+3*nTri_Elem1(la)*nTri_Elem1(lb+1)+3*nTri_Elem1(la+1)*nTri_Elem1(lb)+nComp*nTri_Elem1(la)*nTri_Elem1(lb)
if (lb > 0) Mem = Mem+3*nTri_Elem1(la)*nTri_Elem1(lb-1)
if (la > 0) Mem = Mem+3*nTri_Elem1(la-1)*nTri_Elem1(lb)
Mem = Mem+MemH+MemR

end subroutine MAGMem
