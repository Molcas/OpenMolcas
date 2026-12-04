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
subroutine DMRG_TDM1_Spin(LSYM1,MPLET1,MSPROJ1,LSYM2,MPLET2,MSPROJ2,NASHT,ISTATE,JSTATE,job1,job2,SIJ,GAA,GAB,GBA,GBB)
! The overlap and the spin blocks of the 1-particle transition density
! matrix between two MPS (QCMaquis), in the layout of SD_TDM1_Spin.
! Only the AA and BB blocks are available.

use qcmaquis_info, only: qcm_prefixes
use qcmaquis_interface_mpssi, only: qcmaquis_mpssi_get_onetdm_spin, qcmaquis_mpssi_overlap
use rassi_global_arrays, only: LROOT
use Symmetry_Info, only: MUL
use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Zero
use Definitions, only: wp, iwp, u6

implicit none
integer(kind=iwp), intent(in) :: LSYM1, MPLET1, MSPROJ1, LSYM2, MPLET2, MSPROJ2, NASHT, ISTATE, JSTATE, job1, job2
real(kind=wp), intent(out) :: SIJ, GAA(NASHT,NASHT), GAB(NASHT,NASHT), GBA(NASHT,NASHT), GBB(NASHT,NASHT)
integer(kind=iwp) :: IORB, JORB, NSPD1
real(kind=wp), allocatable :: TDMAA(:), TDMBB(:)

! Overlap:
SIJ = Zero
if ((MPLET1 == MPLET2) .and. (MSPROJ1 == MSPROJ2)) &
  SIJ = qcmaquis_mpssi_overlap(qcm_prefixes(job1),LROOT(istate),qcm_prefixes(job2),LROOT(jstate),.true.)

! Let's allocate two different arrays for the AA and BB components
! because that's easier for the new QCMaquis interface
NSPD1 = NASHT**2
call mma_allocate(TDMAA,nSPD1,Label='TDMAA')
call mma_allocate(TDMBB,nSPD1,Label='TDMBB')
TDMAA(:) = Zero
TDMBB(:) = Zero

if (abs(MSPROJ1-MSPROJ2) <= 2) then
  if (MUL(LSYM1,LSYM2) /= 1) then
    write(u6,*) 'MPS property density with spatial symm irrep > 1: FIXME!'
    call abend()
  end if
  ! calculate 1-TDMs: Must always be calculated with the higher multiplicity as <T|o|S>
  ! where T always has a higher multiplicity than S
  if (MPLET1 < MPLET2) then
    call qcmaquis_mpssi_get_onetdm_spin(qcm_prefixes(job2),LROOT(JSTATE),qcm_prefixes(job1),LROOT(ISTATE),TDMAA,TDMBB,NSPD1)
  else
    call qcmaquis_mpssi_get_onetdm_spin(qcm_prefixes(job1),LROOT(ISTATE),qcm_prefixes(job2),LROOT(JSTATE),TDMAA,TDMBB,NSPD1)
  end if
end if

! transpose from row-major order, as it comes from C++ this way
do JORB=1,NASHT
  do IORB=1,NASHT
    GAA(IORB,JORB) = TDMAA(JORB+NASHT*(IORB-1))
    GBB(IORB,JORB) = TDMBB(JORB+NASHT*(IORB-1))
  end do
end do
GAB(:,:) = Zero
GBA(:,:) = Zero

call mma_deallocate(TDMAA)
call mma_deallocate(TDMBB)

end subroutine DMRG_TDM1_Spin
