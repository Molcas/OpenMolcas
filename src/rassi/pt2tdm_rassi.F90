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

! CASPT2 transition densities in RASSI (keyword PT2D).
! CASPT2 (keyword TRDM) writes to the file PT2TDM the first-order
! correction dD^KL(AO) = <K|E|L>(1st order) - <K|E|L>(0th order) of
! the spin-free transition densities of its final states. For job j
! RASSI reads it from the file PT2TDnnn (nnn = j, as JOBnnn), if there
! is one; with a single job and no PT2TD001, from PT2TDM
! ($Project.PT2TDM). The zeroth-order part is what RASSI computes
! itself for the JobMix states, so the correction is added to TDMZZ
! right after it is formed, for pairs of states of the same job: all
! spin-free properties (and what is built on them, SO states included)
! then use the CASPT2 densities, while the spin densities (TSDMZZ,
! WDMZZ), and so the spin-orbit coupling, stay at the CASSCF level.
! Spin-free transition densities between jobs of different spin
! vanish; between jobs of the same spin they stay at the zeroth order
! (no common Psi1). A job without a file stays at the zeroth order; at
! least one file must exist.
! Restriction (checked at input, PT2TDM_Check): C1. The densities are
! those of the JobMix states (EJOB).
! Memory: nB^2 N_j^2 8-byte words for each job j with a file (nB basis
! functions, N_j states), kept until the end of RASSI; mma_allocate
! stops the run if the memory is short.

module PT2TDM_RASSI

use Cntrl, only: NJOB
use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Zero
use Definitions, only: wp, iwp, u6

implicit none
private

logical(kind=iwp) :: Do_PT2TDM = .false., Loaded = .false.
! iSlot(j): position of job j in DD (0: no file); nSt(k): states of slot k
integer(kind=iwp), allocatable :: iSlot(:), nSt(:)
real(kind=wp), allocatable :: DD(:,:,:,:,:)

public :: Do_PT2TDM, PT2TDM_Add, PT2TDM_Check, PT2TDM_Free

contains

! input checks (INPCTL_RASSI)
subroutine PT2TDM_Check()

  use Symmetry_Info, only: nIrrep

  if (.not. Do_PT2TDM) return
  if (nIrrep /= 1) then
    call WarningMessage(2,'PT2D is only available without symmetry (C1).')
    call Quit_OnUserError()
  end if

end subroutine PT2TDM_Check

subroutine PT2TDM_Load()

  use rassi_data, only: NBASF

  integer(kind=iwp) :: iDisk, iHdr(2), J, K, L, Lu, MxSt, nB, nSlot
  logical(kind=iwp) :: Exists
  character(len=8) :: FName(NJOB)
  integer(kind=iwp), external :: isFreeUnit

  Loaded = .true.
  nB = NBASF(1)
  call mma_allocate(iSlot,NJOB,Label='PT2TDM_Slot')
  call mma_allocate(nSt,NJOB,Label='PT2TDM_nSt')
  iSlot(:) = 0
  nSt(:) = 0
  ! the files and their headers
  nSlot = 0
  do J=1,NJOB
    write(FName(J),'(a,i3.3)') 'PT2TD',J
    call f_Inquire(FName(J),Exists)
    if ((.not. Exists) .and. (NJOB == 1)) then
      ! a single job: the file of the last CASPT2 ($Project.PT2TDM), as for JOBIPH
      FName(J) = 'PT2TDM'
      call f_Inquire(FName(J),Exists)
    end if
    if (.not. Exists) cycle
    Lu = isFreeUnit(30)
    call DaName(Lu,FName(J))
    iDisk = 0
    call iDaFile(Lu,2,iHdr,2,iDisk)
    call DaClos(Lu)
    if (iHdr(2) /= nB) call SysAbendMsg('PT2TDM_Load','PT2D: '//FName(J)//' does not match the basis set','')
    nSlot = nSlot+1
    iSlot(J) = nSlot
    nSt(nSlot) = iHdr(1)
  end do
  if (nSlot == 0) then
    call WarningMessage(2,'PT2D: no file PT2TDnnn or PT2TDM; use the keyword TRDM in CASPT2.')
    call Quit_OnUserError()
  end if
  MxSt = maxval(nSt(1:nSlot))
  call mma_allocate(DD,nB,nB,MxSt,MxSt,nSlot,Label='PT2TDM_DD')
  DD(:,:,:,:,:) = Zero
  write(u6,*)
  do J=1,NJOB
    if (iSlot(J) == 0) then
      write(u6,'(1x,a,i3,a)') 'PT2D: job',J,': no '//trim(FName(J))//', zeroth-order (CASSCF) transition densities'
      cycle
    end if
    Lu = isFreeUnit(30)
    call DaName(Lu,FName(J))
    iDisk = 0
    call iDaFile(Lu,2,iHdr,2,iDisk)
    do K=1,iHdr(1)
      do L=1,iHdr(1)
        call dDaFile(Lu,2,DD(:,:,K,L,iSlot(J)),nB*nB,iDisk)
      end do
    end do
    call DaClos(Lu)
    write(u6,'(1x,a,i3,a,i4,a)') 'PT2D: job',J,': '//trim(FName(J))//',',iHdr(1), &
                                 ' states, spin-free transition densities to first order'
  end do
  write(u6,'(1x,a)') 'PT2D: spin densities and spin-orbit coupling at the CASSCF level'
  write(u6,*)

end subroutine PT2TDM_Load

subroutine PT2TDM_Add(IState,JState,TDMZZ,nTDMZZ,iEmpty)

  use rassi_global_arrays, only: JBNUM, LROOT

  integer(kind=iwp), intent(in) :: IState, JState, nTDMZZ
  real(kind=wp), intent(inout) :: TDMZZ(nTDMZZ)
  integer(kind=iwp), intent(inout) :: iEmpty
  integer(kind=iwp) :: J, K, L, nB

  if (.not. Loaded) call PT2TDM_Load()
  J = JBNUM(IState)
  if (JBNUM(JState) /= J) return
  if (iSlot(J) == 0) return
  K = LROOT(IState)
  L = LROOT(JState)
  if (max(K,L) > nSt(iSlot(J))) call SysAbendMsg('PT2TDM_Add','PT2D: root not in the CASPT2 transition densities','')
  nB = size(DD,1,kind=iwp)
  TDMZZ(1:nB*nB) = TDMZZ(1:nB*nB)+reshape(DD(:,:,K,L,iSlot(J)),[nB*nB])
  if (mod(iEmpty,2) == 0) iEmpty = iEmpty+1

end subroutine PT2TDM_Add

subroutine PT2TDM_Free()

  if (.not. Loaded) return
  call mma_deallocate(iSlot)
  call mma_deallocate(nSt)
  call mma_deallocate(DD)
  Loaded = .false.

end subroutine PT2TDM_Free

end module PT2TDM_RASSI
