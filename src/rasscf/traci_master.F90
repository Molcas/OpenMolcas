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

!#define _DEBUGPRINT_
subroutine TRACI_MASTER(JOBDISK,JOBIPH,CMOMO)

use CI_Lib, only: CI_Lib_Transform
use TRACI_LT_Mod, only: TRACI_LT
use CI_Lib_Info, only: CI_Lib_Space
use rasscf_global, only: NROOTS
use Orbital_Spaces, only: nSym, NASH
use rasscf_global, only: NAC, nCSF=>nConf
use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Zero
use Definitions, only: wp, iwp
#ifdef _DEBUGPRINT_
use Definitions, only: u6
#endif

implicit none
integer(kind=iwp), intent(inout) :: JOBDISK
integer(kind=iwp), intent(in) :: JOBIPH
real(kind=wp), intent(in) :: CMOMO(*)
integer(kind=iwp) :: JDISK, JROOT
real(kind=wp), allocatable :: CI_Vector(:), LT(:)
integer(kind=iwp), parameter :: iState=1

call mma_allocate(CI_Vector,nCSF,Label='CI_Vector')

! The transformation matrix T of the CI vector from the MO-MO
! transformation matrix (TRACI_LT)
call mma_allocate(LT,NAC**2,Label='LT')
call TRACI_LT(CMOMO,LT)

JDISK = JOBDISK
do JROOT=1,NROOTS
  ! Read CI vector in SG format
  call DDAFILE(JOBIPH,2,CI_Vector,nCSF,JDISK)

!CI_Vector(:) = [ &
!   -0.9246364863243709_wp, &
!    0.3808508476526229_wp, &
!    0.0000000000000042_wp  &
!]

!LT(:) = [ &
!    1.0950887694440439_wp, &
!   -0.4463400194498248_wp, &
!    0.4075834141522822_wp, &
!    0.9131679804438881_wp  &
!]

  call CI_Lib_Transform(iState,CI_Lib_Space(iState)%STSym,NAC**2,LT,nCSF,CI_Vector)

  Call VecPhase(CI_Vector,nCSF)
  call DDAFILE(JOBIPH,1,CI_Vector,nCSF,JOBDISK)
end do

call mma_deallocate(CI_Vector)
call mma_deallocate(LT)

end subroutine TRACI_MASTER
