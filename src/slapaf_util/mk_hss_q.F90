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

subroutine Mk_Hss_Q()

use Slapaf_Info, only: BMx, BSet, Coor, Cx, Delta, DipM, HSet, iter, lNmHss, mTROld, mTtAtm, nDimBC, NmIter, dqInt, mRowH, qInt
use Constants, only: Zero, Two, Half
use Definitions, only: wp, iwp, u6

implicit none
integer(kind=iwp) :: iNeg, mInt, nsAtom
real(kind=wp) :: ZeroH(9), rDum(1)

#include "warnings.h"

! Compute the Hessian in internal coordinates.

!#define _DEBUGPRINT_
#ifdef _DEBUGPRINT_
call RecPrt('Mk_Hss_Q: DipM',' ',DipM,size(DipM,1),size(DipM,2))
#endif
if ((lNmHss .or. allocated(mRowH)) .and. (iter == NmIter)) then
  mInt = nDimBC-mTROld
  nsAtom = size(Coor,2)
  call Put_dArray('Unique Coordinates',Cx,3*nsAtom)
  call Put_Coord_New(Cx,nsAtom)

  ! A monatomic system has no rotational or vibrational degrees of freedom.
  if ((mTtAtm == 1) .and. (mInt == 0)) then
    ZeroH(:) = Zero
    rDum(1) = Zero
    call Put_dArray('Hss_X',ZeroH,nDimBC**2)
    call Put_dArray('Hss_Q',rDum,0)
    call Put_dArray('Hss_upd',rDum,0)
    write(u6,*)
    call Monoatomic_Thermo()
    write(u6,*)
    write(u6,'(A)') ' Monatomic system: no vibrational geometry step.'
    call Quit(_RC_ALL_IS_WELL_)
    return
  end if
  if (allocated(mRowH)) then
    if (BSet .and. HSet) call Hss_Q()
    call RowHessian(NmIter,mInt,Delta/(Two+Half))
  else
    call FormNumHess(iter,mInt,Delta,nsAtom,iNeg,DipM)
  end if

  Coor(:,:) = Cx(:,:,1)
  call Get_dArray('BMxOld',BMx,size(Coor)*size(qInt,1))
  qInt(:,Iter) = qInt(:,1)
  dqInt(:,Iter) = dqInt(:,1)
else if (BSet .and. HSet) then
  call Hss_Q()
end if
!                                                                      *
!***********************************************************************
!                                                                      *
return

end subroutine Mk_Hss_Q

subroutine Monoatomic_Thermo()

use Slapaf_Info, only: dMass, lTherm, nUserPT, UserP, UserT
use Constants, only: Zero, One, uToau
use Definitions, only: wp, iwp, u6

implicit none
integer(kind=iwp) :: iMult, ios, nsRot
logical(kind=iwp) :: Found
real(kind=wp) :: TotalM, TRotA, TRotB, TRotC, Energy, EVal(0)
character(len=64) :: env

if (.not. lTherm) return

if (.not. allocated(dMass)) call SysAbendMsg('Monoatomic_Thermo','Atomic masses unavailable.','')
if (size(dMass) /= 1) call SysAbendMsg('Monoatomic_Thermo','Expected one atomic mass.','')
TotalM = dMass(1)/uToau
if (TotalM <= Zero) call SysAbendMsg('Monoatomic_Thermo','Invalid atomic mass.','')
call Get_dScalar('Last energy',Energy)

! Use the same RunFile multiplicity as Thermo_Driver. Retain the optional override.
call get_environment_variable('MOLCAS_MONOATOMIC_DEGENERACY',env,status=ios)
if ((ios == 0) .and. (len_trim(env) > 0)) then
  read(env,*,iostat=ios) iMult
  if (ios /= 0) call SysAbendMsg('Monoatomic_Thermo','Invalid MOLCAS_MONOATOMIC_DEGENERACY.','')
else if ((ios == -1) .or. (ios > 1)) then
  call SysAbendMsg('Monoatomic_Thermo','Cannot read MOLCAS_MONOATOMIC_DEGENERACY.','')
else
  call Qpg_iScalar('Multiplicity',Found)
  if (.not. Found) call SysAbendMsg('Monoatomic_Thermo','RunFile multiplicity unavailable.','')
  call Get_iScalar('Multiplicity',iMult)
end if
if (iMult < 1) call SysAbendMsg('Monoatomic_Thermo','Invalid electronic degeneracy.','')

if (UserP <= Zero) UserP = One

! ThermoChem_ identifies absent rotations by temperatures greater than 1.0e99 K.
! Bypass Rotation: a single atom has three vanishing moments of inertia.
TRotA = 1.0e100_wp
TRotB = TRotA
TRotC = TRotA
nsRot = 1

write(u6,*)
call CollapseOutput(1,'Thermochemistry')
write(u6,'(A,F14.6)') ' Atomic mass (u): ',TotalM
write(u6,'(A,I0)') ' Electronic degeneracy: ',iMult
call ThermoChem_(UserT,UserP,TotalM,TRotA,TRotB,TRotC,nUserPT,nsRot,iMult,EVal,0,.true.,Energy)
call CollapseOutput(0,'Thermochemistry')

end subroutine Monoatomic_Thermo
