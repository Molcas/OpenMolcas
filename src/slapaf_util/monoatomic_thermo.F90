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

subroutine Monoatomic_Thermo()

use Slapaf_Info, only: dMass, lTherm, nUserPT, UserP, UserT
use Constants, only: Zero, One, uToau
use Definitions, only: wp, iwp, u6

implicit none
integer(kind=iwp) :: iMult, ios, nsRot
real(kind=wp) :: Energy, EVal(0), TotalM, TRotA, TRotB, TRotC
logical(kind=iwp) :: Found
character(len=64) :: env

if (.not. lTherm) return

if (.not. allocated(dMass)) call SysAbendMsg('Monoatomic_Thermo','Atomic masses unavailable.','')
if (size(dMass,kind=iwp) /= 1) call SysAbendMsg('Monoatomic_Thermo','Expected one atomic mass.','')
TotalM = dMass(1)/uToau
if (TotalM <= Zero) call SysAbendMsg('Monoatomic_Thermo','Invalid atomic mass.','')
call Get_dScalar('Last energy',Energy)

! Use the same RunFile multiplicity as Thermo_Driver. Retain the optional override.
call get_environment_variable('MOLCAS_MONOATOMIC_DEGENERACY',env,status=ios)
if ((ios == 0) .and. (len_trim(env,kind=iwp) > 0)) then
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
