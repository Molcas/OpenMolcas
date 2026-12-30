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

!> The coefficients of the members of DERFG3_MEMBERS as matrices for DGEMM,
!> for the CPU and the GPU path of DERFG3: CG(v,tu) =
!> DG3(tuvxyz)-EPSA(v)*DF3(tuvxyz) and CF(v,tu) = DF3(tuvxyz) (v is the column
!> of BUFX; tu the pair in the buffer); IFF /= 1: CG = DG3 only, CF is not
!> used. IBMN, IBMX: the range of tu, zero where a member has no element.
subroutine DERFG3_CGCF(IFF,NLEV,NG3,DG3,DF3,NBUFX,NVEC,IVLEV_TMP,ICOL_TMP,IG3OFF_TMP,IB_TMP,NCOL,NBUF1,CG,CF,IBMN,IBMX)

use CI_Lib_Info, only: CI_Lib_Space
use caspt2_module, only: EPSA
use Constants, only: Zero
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: IFF, NLEV, NG3, NBUFX, NVEC, IVLEV_TMP(NVEC), ICOL_TMP(NVEC), IG3OFF_TMP(NVEC), IB_TMP(2,NVEC), &
                                 NCOL, NBUF1
real(kind=wp), intent(in) :: DG3(NG3), DF3(NG3)
real(kind=wp), intent(inout) :: CG(NBUFX,NBUF1), CF(NLEV,NBUF1)
integer(kind=iwp), intent(out) :: IBMN, IBMX
integer(kind=iwp) :: IB1, IB2, IG3, IVEC, IVLEV, NB
integer(kind=iwp), parameter :: iState = 1

IBMN = minval(IB_TMP(1,:))
IBMX = maxval(IB_TMP(2,:))
CG(1:NCOL,IBMN:IBMX) = Zero
if (IFF == 1) CF(:,IBMN:IBMX) = Zero
do IVEC=1,NVEC
  IVLEV = IVLEV_TMP(IVEC)
  IG3 = IG3OFF_TMP(IVEC)
  IB1 = IB_TMP(1,IVEC)
  IB2 = IB_TMP(2,IVEC)
  NB = IB2-IB1+1
  CG(ICOL_TMP(IVEC),IB1:IB2) = DG3(IG3+1:IG3+NB)
  if (IFF == 1) then
    CF(IVLEV,IB1:IB2) = DF3(IG3+1:IG3+NB)
    CG(IVLEV,IB1:IB2) = CG(IVLEV,IB1:IB2)-EPSA(CI_Lib_Space(iState)%L2Act(IVLEV))*CF(IVLEV,IB1:IB2)
  end if
end do

end subroutine DERFG3_CGCF
