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

module VecStore_Mod
! Store of the RHS vectors in memory (default; off with VECDisk). The cases 1-11 (A-G) of an RHS vector that is in the store are
! kept in one array of this process instead of on the file LURHS(iVec); every transfer of a slot of such a vector goes
! through RHS_Slot_IO to VecStore_IO. Case H (cases 12, 13) stays where it was (on disk, or in memory with HDIRect).
! In parallel runs each process keeps the columns of its own file only (RHS_DISTRIBUTION); there is no communication.
!
! Which vectors: those the run uses (1-6; 7, 8 for gradients and NAC; 9, 10 with SGSPrec), whole vectors, in the order of
! their disk traffic (VecOrder), as many as fit into 1/VecStore_MemFactor of the memory available at the end of PT2INI.
! With HDIRect the memory for case H as whole blocks (Schur_H_Reserve) and a margin are left free first. All processes
! keep the same number of vectors (the smallest over the processes). The array is allocated once (VecStore_Init, end of
! PT2INI), so every later query of the free memory sees the same reduction in all states and passes; it lives as long as
! the files (VecStore_Free, CLSFLS), and it is zero at the start, as the slots of a new file.
!
! Label CASPT2_VECSTORE (only with the keyword VECMem, the same on all processes): 1, 1 if only a part of the vectors fits (else 0),
! 1 if a slot transfer was served from memory (else 0).

use caspt2_module, only: nASup, nISup, nSym
use InputData, only: Input
#ifdef _MOLCAS_MPP_
use Para_Info, only: Is_Real_Par
#endif
use stdalloc, only: mma_allocate, mma_deallocate, mma_maxDBLE
use Constants, only: Zero, One
use Definitions, only: wp, iwp, u6, RtoB

implicit none
private

! Highest vector number on LURHS, highest case in the store
integer(kind=iwp), parameter :: MxVec = 10, MxCaseS = 11
! At most 1/VecStore_MemFactor of the available memory goes to the store; with HDIRect, after leaving the case-H reserve,
! a further 1/HMarginFactor is left for the arrays allocated between PT2INI and the case-H decision
integer(kind=iwp), parameter :: VecStore_MemFactor = 4, HMarginFactor = 10
! Order in which vectors are taken: measured disk traffic (most first)
integer(kind=iwp), parameter :: VecOrder(MxVec) = [4,5,3,2,1,6,7,8,9,10]

! Offset (reals, from the start of a vector) and length of the slot of block (iSym,iCase) of this process
integer(kind=iwp) :: SlotLen(8,MxCaseS) = 0, SlotOff(8,MxCaseS) = 0
! Length of one vector in the store (reals), offset of each vector in Store (-1: not in the store)
integer(kind=iwp) :: nVecLen = 0, VecOff(MxVec) = -1
! Number of vectors the run uses and number kept in memory, number of slot transfers served from memory
integer(kind=iwp) :: nMemIO = 0, nStored = 0, nWanted = 0
real(kind=wp), allocatable :: Store(:)

public :: VecStore_Free, VecStore_Has, VecStore_Init, VecStore_IO

contains

subroutine VecStore_Init()
  ! Decide which RHS vectors are kept in memory and allocate the store (end of PT2INI; nothing with VECDisk).

  use caspt2_global, only: do_grad, do_nac, iPrGlb
  use Schur_Solver, only: Schur_H_Reserve
  use PrintLevel, only: USUAL, VERBOSE

  integer(kind=iwp) :: iCase, iHi, iLo, iSym, iV, iVec, jHi, jLo, M0, nFit, XMax
  logical(kind=iwp) :: Wanted(MxVec)
  real(kind=wp), parameter :: MiB_per_Real = real(RtoB,kind=wp)/1048576.0_wp

  if (Input%VecDisk) return

  ! Slot table of this process: the same layout as the file (RHS_INIT), cases 1-11
  nVecLen = 0
  do iCase=1,MxCaseS
    do iSym=1,nSym
      SlotOff(iSym,iCase) = nVecLen
      SlotLen(iSym,iCase) = 0
      if (nASup(iSym,iCase)*nISup(iSym,iCase) == 0) cycle
      call RHS_DISTRIBUTION(nASup(iSym,iCase),nISup(iSym,iCase),iLo,iHi,jLo,jHi)
      SlotLen(iSym,iCase) = nASup(iSym,iCase)*(jHi-jLo+1)
      nVecLen = nVecLen+SlotLen(iSym,iCase)
    end do
  end do

  ! Vectors this run uses
  Wanted(:) = .false.
  Wanted(1:6) = .true.
  if (do_grad .or. do_nac) Wanted(7:8) = .true.
  if (Input%SchurSGS) Wanted(9:10) = .true.
  nWanted = count(Wanted,kind=iwp)

  ! Memory for the store on this process, whole vectors
  call mma_maxDBLE(M0)
  XMax = M0/VecStore_MemFactor
  if (Input%SchurDirectH) XMax = min(XMax,M0-Schur_H_Reserve()-M0/HMarginFactor)
  if (nVecLen == 0) then
    nFit = nWanted
  else
    nFit = min(nWanted,max(0,XMax)/nVecLen)
  end if
# ifdef _MOLCAS_MPP_
  if (Is_Real_Par()) call GAIGOP_SCAL(nFit,'min')
# endif

  nStored = 0
  VecOff(:) = -1
  do iV=1,MxVec
    iVec = VecOrder(iV)
    if ((.not. Wanted(iVec)) .or. (nStored == nFit)) cycle
    VecOff(iVec) = nStored*nVecLen
    nStored = nStored+1
  end do
  if (nStored > 0) then
    call mma_allocate(Store,nStored*nVecLen,Label='CASPT2_VECSTORE')
    Store(:) = Zero
  end if

  if (iPrGlb >= USUAL) then
    write(u6,'(1x,a,i0,a,i0,a,f12.3,a)') 'VECMem: RHS vectors in memory: ',nStored,' of ',nWanted,' (', &
                                         real(nStored,kind=wp)*real(nVecLen,kind=wp)*MiB_per_Real,' MiB per process)'
    if ((iPrGlb >= VERBOSE) .and. (nStored > 0)) &
      write(u6,'(1x,a,10(1x,i0))') 'VECMem: vectors in memory:',pack([(iVec,iVec=1,MxVec)],VecOff(:) >= 0)
  end if

end subroutine VecStore_Init

function VecStore_Has(iVec,iCase) result(Has)
  ! True if the slots of case iCase of RHS vector iVec are in the store.

  logical(kind=iwp) :: Has
  integer(kind=iwp), intent(in) :: iVec, iCase

  Has = .false.
  if ((iVec < 1) .or. (iVec > MxVec) .or. (iCase < 1) .or. (iCase > MxCaseS)) return
  Has = (VecOff(iVec) >= 0)

end function VecStore_Has

subroutine VecStore_IO(iVec,iOpt,Buf,N,iSym,iCase)
  ! Write (iOpt = 1) or read (iOpt = 2) the first N reals of the slot of block (iSym,iCase) of RHS vector iVec in the
  ! store (VecStore_Has must be true), as RHS_Slot_IO does on the file.

  integer(kind=iwp), intent(in) :: iVec, iOpt, N, iSym, iCase
  real(kind=wp), intent(inout) :: Buf(N)
  integer(kind=iwp) :: iOff

  if (N > SlotLen(iSym,iCase)) call SysAbendMsg('VecStore_IO','Transfer longer than the slot of the block',' ')
  if (N <= 0) return
  iOff = VecOff(iVec)+SlotOff(iSym,iCase)
  select case (iOpt)
    case (1)
      Store(iOff+1:iOff+N) = Buf(1:N)
    case (2)
      Buf(1:N) = Store(iOff+1:iOff+N)
    case default
      call SysAbendMsg('VecStore_IO','Unknown option (1 write, 2 read)',' ')
  end select
  nMemIO = nMemIO+1

end subroutine VecStore_IO

subroutine VecStore_Free()
  ! Write the label CASPT2_VECSTORE (keyword VECMem only) and free the store (CLSFLS; nothing with VECDisk).

  integer(kind=iwp) :: iUsed
  real(kind=wp) :: Partial, Used

  if (Input%VecDisk) return

  if (Input%VecMem) then
    iUsed = 0
    if (nMemIO > 0) iUsed = 1
#   ifdef _MOLCAS_MPP_
    if (Is_Real_Par()) call GAIGOP_SCAL(iUsed,'max')
#   endif
    Used = real(iUsed,kind=wp)
    Partial = Zero
    if ((nStored > 0) .and. (nStored < nWanted)) Partial = One
    call Add_Info('CASPT2_VECSTORE',[One,Partial,Used],3,1)
  end if

  call mma_deallocate(Store,safe='*')
  VecOff(:) = -1
  nStored = 0
  nMemIO = 0

end subroutine VecStore_Free

end module VecStore_Mod
