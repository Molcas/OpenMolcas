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

subroutine Mk_RICD_Shells_Union(ABS_Name,BasLib,LuRd)
!***********************************************************************
!                                                                      *
!    Objective: as Mk_RICD_Shells, but the aCD auxiliary basis of each *
!               valence basis set is generated from the products of    *
!               the union of its shells and those of the F12 ABS       *
!               (GATEWAY keywords RICD + ABSB + ABSCholesky).          *
!                                                                      *
! Called from: RdCtl_Seward (instead of Mk_RICD_Shells)                *
!                                                                      *
!***********************************************************************

use Real_Spherical, only: Sphere, Sphere_Free
use Basis_Info, only: dbsc, nCnttp
use Sizes_of_Seward, only: S
use Definitions, only: iwp

implicit none
character(len=*), intent(in) :: ABS_Name, BasLib
integer(kind=iwp), intent(in) :: LuRd
integer(kind=iwp) :: iCnttp, mCnttp, nDiff
logical(kind=iwp) :: DoRys

call StatusLine('Gateway: ','Generating aCD auxiliary basis set from OBS+ABS')
call Setup_OffAO()
call Sphere(S%iAngMx)
nDiff = 0
if (S%iAngMx == 0) nDiff = 2
DoRys = .true.
call SetUp_RW(DoRys,nDiff)
mCnttp = nCnttp
call Mk_Dummy_Shell()
do iCnttp=1,mCnttp
  if (dbsc(iCnttp)%Frag .or. dbsc(iCnttp)%Aux .or. dbsc(iCnttp)%pChrg .or. (dbsc(iCnttp)%nVal == 0)) cycle
  call Mk_Union_acCD(iCnttp,ABS_Name,BasLib,LuRd)
end do
call Set_Basis_Mode('Valence')
call CloseR()
call Sphere_Free()

end subroutine Mk_RICD_Shells_Union
