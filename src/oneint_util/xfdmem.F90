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
! Copyright (C) 1991, Roland Lindh                                     *
!***********************************************************************

subroutine XFdMem( &
#                 define _CALLING_
#                 include "mem_interface.fh"
                 )

use Gateway_global, only: FMM_shortrange
use Index_Functions, only: nTri3_Elem1
use Definitions, only: iwp

implicit none
#include "mem_interface.fh"
integer(kind=iwp) :: iAngV(4), lab, labMax, labMin, lc, ld, MemR, nFlop, nMem

! All multipole orders 0..lr are computed in a single call to Rys

lc = lr
ld = 0
nHer = (la+lb+lc+ld+2)/2
labMin = nTri3_Elem1(max(la,lb)-1)
labMax = nTri3_Elem1(la+lb)-1
lab = labMax-labMin+1

iAngV(1) = la
iAngV(2) = lb
iAngV(3) = lc
iAngV(4) = ld
call MemRys(iAngV,MemR)
! MemRys accounts for the components of order lr only
MemR = MemR+lab*nTri3_Elem1(lr-1)
if (FMM_shortrange) MemR = MemR+lab*nTri3_Elem1(lr-1)

! Memory for the HRR
call mHRR(la,lb,nFlop,nMem)

Mem = max(MemR,nMem)

end subroutine XFdMem
