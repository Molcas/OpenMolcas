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

!> The G3 elements of a DERFG3 subtask (buffer of pairs ip1, one ip3) for one
!> x = IXLEV0: adds the members (v,x) with elements to the lists *_TMP, in
!> the order of G3 (fixed by MKFG3), and advances IG3OFF over all elements of
!> the subtask. Used by the CPU and the GPU path of DERFG3.
!> IP1STA, IP1END: first and last ip1 of the buffer; IQ1: the conjugate pair
!> of IP3; ISYVX: the symmetry of the pairs (v,x); IP1_BUF: the pairs in the
!> buffer. Per member: v, x, the column of BUFX (v for IFF = 1, else the
!> number of the member), the offset in G3, and the first and last ip1.
!> All elements are taken, as in MKFG3 without boxes: MKFG3 leaves out
!> elements only for a GAS reference, where there are no analytic gradients.
subroutine DERFG3_MEMBERS(IFF,IXLEV0,NLEV,IP3,IP1STA,IP1END,IQ1,ISYVX,IDX2IJ,IBUF1,IP1_BUF,NBUFX,NVEC,IVLEV_TMP,IXLEV_TMP, &
                          ICOL_TMP,IG3OFF_TMP,IB_TMP,IG3OFF)

use Index_Functions, only: nTri_Elem
use Symmetry_Info, only: Mul
use CI_Lib_Info, only: CI_Lib_Space
use Definitions, only: iwp

implicit none
integer(kind=iwp), intent(in) :: IFF, IXLEV0, NLEV, IP3, IP1STA, IP1END, IQ1, ISYVX, IDX2IJ(2,NLEV**2), IBUF1, IP1_BUF(IBUF1), NBUFX
integer(kind=iwp), intent(inout) :: NVEC, IVLEV_TMP(NBUFX), IXLEV_TMP(NBUFX), ICOL_TMP(NBUFX), IG3OFF_TMP(NBUFX), IB_TMP(2,NBUFX), &
                                    IG3OFF
integer(kind=iwp) :: IB, IBMN, IBMX, IP1MN, IP1MX, IP2, IVLEV, IXLEV, NB, NTRI1, NTRI2
integer(kind=iwp), parameter :: iState = 1

NTRI1 = nTri_Elem(NLEV-1)
NTRI2 = nTri_Elem(NLEV)
do IP2=IP3,NTRI2
  IVLEV = IDX2IJ(1,IP2)
  IXLEV = IDX2IJ(2,IP2)
  if (Mul(CI_Lib_Space(iState)%ISm(IVLEV),CI_Lib_Space(iState)%ISm(IXLEV)) /= ISYVX) cycle
  ! max and min values of ip1
  IP1MX = NTRI2
  if (IP3 <= NTRI1) then
    IP1MX = NLEV**2
    if (IP2 > NTRI1) IP1MX = IQ1
  end if
  IP1MN = max(IP2,IP1STA)
  IP1MX = min(IP1MX,IP1END)
  ! the corresponding locations in the buffer
  IBMN = 999999
  IBMX = -999999
  do IB=IBUF1,1,-1
    if (IP1_BUF(IB) >= IP1MN) IBMN = IB
  end do
  do IB=1,IBUF1
    if (IP1_BUF(IB) <= IP1MX) IBMX = IB
  end do
  NB = IBMX-IBMN+1
  if (NB <= 0) cycle
  if (IXLEV == IXLEV0) then
    NVEC = NVEC+1
    IVLEV_TMP(NVEC) = IVLEV
    IXLEV_TMP(NVEC) = IXLEV
    ICOL_TMP(NVEC) = IVLEV
    if (IFF /= 1) ICOL_TMP(NVEC) = NVEC
    IG3OFF_TMP(NVEC) = IG3OFF
    IB_TMP(1,NVEC) = IBMN
    IB_TMP(2,NVEC) = IBMX
  end if
  IG3OFF = IG3OFF+NB
end do

end subroutine DERFG3_MEMBERS
