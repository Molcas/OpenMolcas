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
! Copyright (C) 2025, Yoshio Nishimoto                                 *
!***********************************************************************

! Construct a dynamically-weighted density which is used for reaction field

subroutine DWDens_RASSCF(CMO,D1A,RCT_FS,IFINAL)

use RAS_Solver, only: Solver_State_RDMs
use rasscf_global, only: Ener, IADR15, IROOT, ITER, lRoots, NAC, NACPAR, NACPR2, nRoots
use DWSol, only: DWSol_pos, DWSol_wgt, W_SOLV
use rasscf_files, only: JOBIPH
use CI_Input, only: NACTEL
use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Zero, One
use Definitions, only: wp, iwp

implicit none
real(kind=wp), intent(in) :: CMO(*)
real(kind=wp), intent(out) :: D1A(NACPAR), RCT_FS(NACPAR)
integer(kind=iwp), intent(in) :: IFINAL
integer(kind=iwp) :: i, ITERcurr, j, jDisk
real(kind=wp) :: rdum(1), wgt
real(kind=wp), allocatable :: DA_ave(:), DS_ave(:), DStmp(:), Dtmp(:), DX(:), PAtmp(:), PTmp(:)

call mma_allocate(DA_ave,NACPAR,Label='DA_ave')
call mma_allocate(DS_ave,NACPAR,Label='DS_ave')
call mma_allocate(DX,NACPAR,Label='DX')
DA_ave(:) = Zero
DS_ave(:) = Zero

ITERcurr = 1
if (ITER /= 1) ITERcurr = ITER-1
call DWSol_wgt(2,ENER(IROOT(1:nRoots),ITERcurr))

if ((iFinal == 0) .or. (iFinal == 1)) then
  jDisk = IADR15(3)
  do i=1,lRoots
    call DDaFile(JOBIPH,2,DX,NACPAR,jDisk)
    call DDaFile(JOBIPH,2,RCT_FS,NACPAR,jDisk)
    call DDaFile(JOBIPH,0,rdum,NACPR2,jDisk)
    call DDaFile(JOBIPH,0,rdum,NACPR2,jDisk)
    j = DWSol_pos(i,IROOT)
    if (j == 0) cycle
    wgt = W_SOLV(j)
    if (wgt < 1.0e-10_wp) cycle
    DA_ave(:) = DA_ave(:)+wgt*DX(:)
    DS_ave(:) = DS_ave(:)+wgt*RCT_FS(:)
  end do
else if (iFinal == 2) then
  ! the densities of the states of the current solution, from the CI solver
  call mma_allocate(Dtmp,NAC**2,Label='Dtmp')
  call mma_allocate(DStmp,NAC**2,Label='DStmp')
  call mma_allocate(Ptmp,NACPR2,Label='Ptmp')
  call mma_allocate(PAtmp,NACPR2,Label='PAtmp')
  do i=1,lRoots
    j = DWSol_pos(i,IROOT)
    if (j == 0) cycle
    wgt = W_SOLV(j)
    if ((NAC >= 1) .and. (NACTEL > 0)) then
      call Solver_State_RDMs(i,Dtmp,DStmp,Ptmp,PAtmp)
    else
      Dtmp(:) = Zero
      DStmp(:) = Zero
    end if
    DA_ave(1:NACPAR) = DA_ave(1:NACPAR)+wgt*Dtmp(1:NACPAR)
    DS_ave(1:NACPAR) = DS_ave(1:NACPAR)+wgt*DStmp(1:NACPAR)
  end do
  call mma_deallocate(PAtmp)
  call mma_deallocate(DStmp)
  call mma_deallocate(Dtmp)
  call mma_deallocate(Ptmp)
end if

! Construct D-ACTIVE AND D-INACTIVE IN AO BASIS

DX(:) = DS_ave(:)
call DBLOCK(DX)
call Get_D1A_RASSCF(CMO,DX,RCT_FS)

DX(:) = DA_ave(:)
call DBLOCK(DX)
call Get_D1A_RASSCF(CMO,DX,D1A)

call mma_deallocate(DA_ave)
call mma_deallocate(DS_ave)
call mma_deallocate(DX)

end subroutine DWDens_RASSCF
