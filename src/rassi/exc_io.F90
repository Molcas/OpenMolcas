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
! Copyright (C) 2026, Andy Kaiser                                      *
!***********************************************************************

module Exc_IO
! Data of one monomer for the excitonic couplings (keywords MONA/MONB of
! RASSI), kept in one direct-access file per monomer, EXCMON1 (A) and
! EXCMON2 (B), written by the RASSI run of that monomer and read by the
! RASSI run of the other monomer (and by later runs).
!
! The file starts with a header: magic number, version, completeness flag,
! number of states and a table of contents with address, length and type
! of every item. Items are
!   ExcCMO   CMOs of the monomer in the dimer basis (with several JobIphs: common
!            orbitals of all JobIphs, see Exc_Orb)
!   ExcShell number of inactive and active orbitals
!   ExcSymm  number of irreps, NBASF, NISH, NASH per irrep (with symmetry)
!   ExcEner  RASSI state energies
!   ExcDip   dipole matrix <i|r|j> (x, y, z) of the RASSI states
! and, per ordered state pair (i,j),
!   ExcM     spin-summed 1-TDM in the MO basis
!   ExcG     active 2-TDM
!   ExcWK    Coulomb intermediate V(J) = sum_gd D(gd) L(gd,J)
!   ExcTra   inactive and active orbitals of the states i and j in the orbitals
!            ExcCMO (only with several JobIphs, see Exc_Orb)
!
! The file of the current monomer is opened by Exc_IO_Open; its table of
! contents is kept in memory and written (and marked complete) by
! Exc_IO_Close. The file of the other monomer is opened on first access.

use stdalloc, only: mma_allocate, mma_deallocate
use Definitions, only: wp, iwp, u6

implicit none
private

integer(kind=iwp), parameter :: ExcCMO = 1, ExcShell = 2, ExcSymm = 3, ExcEner = 4, ExcDip = 5, ExcM = 6, ExcG = 7, ExcWK = 8, &
                                ExcTra = 9
integer(kind=iwp), parameter :: nSingle = 5, nPairKind = 4, nHdr0 = 8, Magic = 1785062915, Version = 3, &
                                tReal = 1, tInt = 2

type Exc_File_Type
  logical(kind=iwp) :: IsOpen = .false.
  integer(kind=iwp) :: Lu = 0, nState = 0, nSlot = 0, iDiskEnd = 0
  integer(kind=iwp), allocatable :: Toc(:,:) ! (3,nSlot): address, length, type
end type Exc_File_Type

type(Exc_File_Type) :: ExcF(2)
integer(kind=iwp) :: iOwn = 0

public :: Exc_GetI, Exc_GetR, Exc_IO_Close, Exc_IO_Open, Exc_Len, Exc_nState, Exc_PutI, Exc_PutR, ExcCMO, ExcDip, ExcEner, &
          ExcG, ExcM, ExcShell, ExcSymm, ExcTra, ExcWK

contains

subroutine Exc_IO_Open(iMon,nState)
! open the file of the current monomer iMon (1 = A, 2 = B) for writing

  integer(kind=iwp), intent(in) :: iMon, nState
  integer(kind=iwp), external :: isFreeUnit

  call Check_Mon(iMon)
  if (ExcF(iMon)%IsOpen) call Close_One(iMon,.false.)
  iOwn = iMon
  ExcF(iMon)%nState = nState
  ExcF(iMon)%nSlot = nSingle+nPairKind*nState**2
  call mma_allocate(ExcF(iMon)%Toc,3,ExcF(iMon)%nSlot,Label='ExcToc')
  ExcF(iMon)%Toc(:,:) = 0
  ExcF(iMon)%Lu = isFreeUnit(10)
  call DaName(ExcF(iMon)%Lu,FileName(iMon))
  ExcF(iMon)%IsOpen = .true.
  ! header, marked as incomplete until Exc_IO_Close
  call Write_Header(iMon,0)

end subroutine Exc_IO_Open

subroutine Exc_IO_Close()
! write the table of contents of the current monomer, close all files

  integer(kind=iwp) :: iMon

  do iMon=1,2
    if (ExcF(iMon)%IsOpen) call Close_One(iMon,iMon == iOwn)
  end do
  iOwn = 0

end subroutine Exc_IO_Close

subroutine Exc_PutR(iKind,i,j,Buf,n)
! write a real item of the current monomer (i, j: state pair, ignored for single items)

  integer(kind=iwp), intent(in) :: iKind, i, j, n
  real(kind=wp), intent(in) :: Buf(*)
  integer(kind=iwp) :: iDisk, iSlot
  real(kind=wp), allocatable :: Tmp(:)

  call Put_Slot(iKind,i,j,n,tReal,iSlot,iDisk)
  ! dDaFile has Buf intent(inout)
  call mma_allocate(Tmp,n,Label='ExcTmp')
  Tmp(:) = Buf(1:n)
  call dDaFile(ExcF(iOwn)%Lu,1,Tmp,n,iDisk)
  call mma_deallocate(Tmp)
  call Put_Done(iDisk)

end subroutine Exc_PutR

subroutine Exc_PutI(iKind,i,j,Buf,n)
! write an integer item of the current monomer

  integer(kind=iwp), intent(in) :: iKind, i, j, n
  integer(kind=iwp), intent(in) :: Buf(*)
  integer(kind=iwp) :: iDisk, iSlot
  integer(kind=iwp), allocatable :: Tmp(:)

  call Put_Slot(iKind,i,j,n,tInt,iSlot,iDisk)
  ! iDaFile has Buf intent(inout)
  call mma_allocate(Tmp,n,Label='ExcTmp')
  Tmp(:) = Buf(1:n)
  call iDaFile(ExcF(iOwn)%Lu,1,Tmp,n,iDisk)
  call mma_deallocate(Tmp)
  call Put_Done(iDisk)

end subroutine Exc_PutI

subroutine Exc_GetR(iMon,iKind,i,j,Buf,n)
! read the first n elements of a real item of monomer iMon

  integer(kind=iwp), intent(in) :: iMon, iKind, i, j, n
  real(kind=wp), intent(out) :: Buf(*)
  integer(kind=iwp) :: iDisk

  call Get_Slot(iMon,iKind,i,j,n,tReal,iDisk)
  call dDaFile(ExcF(iMon)%Lu,2,Buf,n,iDisk)

end subroutine Exc_GetR

subroutine Exc_GetI(iMon,iKind,i,j,Buf,n)
! read the first n elements of an integer item of monomer iMon

  integer(kind=iwp), intent(in) :: iMon, iKind, i, j, n
  integer(kind=iwp), intent(out) :: Buf(*)
  integer(kind=iwp) :: iDisk

  call Get_Slot(iMon,iKind,i,j,n,tInt,iDisk)
  call iDaFile(ExcF(iMon)%Lu,2,Buf,n,iDisk)

end subroutine Exc_GetI

function Exc_Len(iMon,iKind,i,j)
! length of an item of monomer iMon, 0 if it was not written

  integer(kind=iwp) :: Exc_Len
  integer(kind=iwp), intent(in) :: iMon, iKind, i, j

  call Open_Read(iMon)
  Exc_Len = ExcF(iMon)%Toc(2,Slot(iMon,iKind,i,j))

end function Exc_Len

function Exc_nState(iMon)
! number of states of monomer iMon

  integer(kind=iwp) :: Exc_nState
  integer(kind=iwp), intent(in) :: iMon

  call Open_Read(iMon)
  Exc_nState = ExcF(iMon)%nState

end function Exc_nState

! private routines

function FileName(iMon)

  character(len=7) :: FileName
  integer(kind=iwp), intent(in) :: iMon

  write(FileName,'(A,I1)') 'EXCMON',iMon

end function FileName

subroutine Check_Mon(iMon)

  integer(kind=iwp), intent(in) :: iMon

  if ((iMon < 1) .or. (iMon > 2)) then
    write(u6,*) ' Exc_IO: invalid monomer index',iMon
    call Abend()
  end if

end subroutine Check_Mon

function Slot(iMon,iKind,i,j)

  integer(kind=iwp) :: Slot
  integer(kind=iwp), intent(in) :: iMon, iKind, i, j
  integer(kind=iwp) :: nSt

  nSt = ExcF(iMon)%nState
  if ((iKind >= 1) .and. (iKind <= nSingle)) then
    Slot = iKind
  else if ((iKind > nSingle) .and. (iKind <= nSingle+nPairKind)) then
    if ((i < 1) .or. (i > nSt) .or. (j < 1) .or. (j > nSt)) then
      write(u6,*) ' Exc_IO: state pair out of range',i,j,nSt
      call Abend()
    end if
    Slot = nSingle+(iKind-nSingle-1)*nSt**2+(i-1)*nSt+j
  else
    write(u6,*) ' Exc_IO: invalid item',iKind
    call Abend()
    Slot = 0
  end if

end function Slot

subroutine Put_Slot(iKind,i,j,n,iType,iSlot,iDisk)
! address for writing: the old place if the item fits there, else the end

  integer(kind=iwp), intent(in) :: iKind, i, j, n, iType
  integer(kind=iwp), intent(out) :: iSlot, iDisk

  if (iOwn == 0) then
    write(u6,*) ' Exc_IO: no monomer file open for writing'
    call Abend()
  end if
  iSlot = Slot(iOwn,iKind,i,j)
  if ((ExcF(iOwn)%Toc(2,iSlot) >= n) .and. (ExcF(iOwn)%Toc(3,iSlot) == iType)) then
    iDisk = ExcF(iOwn)%Toc(1,iSlot)
  else
    iDisk = ExcF(iOwn)%iDiskEnd
    ExcF(iOwn)%Toc(1,iSlot) = iDisk
  end if
  ExcF(iOwn)%Toc(2,iSlot) = n
  ExcF(iOwn)%Toc(3,iSlot) = iType

end subroutine Put_Slot

subroutine Put_Done(iDisk)
! iDisk: address after the item just written (beyond the end if appended)

  integer(kind=iwp), intent(in) :: iDisk

  ExcF(iOwn)%iDiskEnd = max(ExcF(iOwn)%iDiskEnd,iDisk)

end subroutine Put_Done

subroutine Get_Slot(iMon,iKind,i,j,n,iType,iDisk)

  integer(kind=iwp), intent(in) :: iMon, iKind, i, j, n, iType
  integer(kind=iwp), intent(out) :: iDisk
  integer(kind=iwp) :: iSlot

  call Open_Read(iMon)
  iSlot = Slot(iMon,iKind,i,j)
  if (ExcF(iMon)%Toc(2,iSlot) == 0) then
    write(u6,*) ' Exc_IO: item',iKind,' of the state pair',i,j,' not found in '//FileName(iMon)
    call Abend()
  end if
  if ((n > ExcF(iMon)%Toc(2,iSlot)) .or. (iType /= ExcF(iMon)%Toc(3,iSlot))) then
    write(u6,*) ' Exc_IO: item',iKind,' of the state pair',i,j,' in '//FileName(iMon)//' has length', &
                ExcF(iMon)%Toc(2,iSlot),', requested',n
    call Abend()
  end if
  iDisk = ExcF(iMon)%Toc(1,iSlot)

end subroutine Get_Slot

subroutine Open_Read(iMon)
! open the file of the other monomer and read its table of contents

  integer(kind=iwp), intent(in) :: iMon
  integer(kind=iwp) :: Hdr0(nHdr0), iDisk
  logical(kind=iwp) :: Exists
  integer(kind=iwp), allocatable :: Hdr(:)
  integer(kind=iwp), external :: isFreeUnit

  call Check_Mon(iMon)
  if (ExcF(iMon)%IsOpen) return
  inquire(file=FileName(iMon),exist=Exists)
  if (.not. Exists) then
    write(u6,*) ' Exc_IO: file '//FileName(iMon)//' not found.'
    if (iMon == 1) then
      write(u6,*) ' It is written by RASSI with the keyword MONA (monomer A).'
    else
      write(u6,*) ' It is written by RASSI with the keyword MONB (monomer B).'
    end if
    call Quit_OnUserError()
  end if
  ExcF(iMon)%Lu = isFreeUnit(10)
  call DaName(ExcF(iMon)%Lu,FileName(iMon))
  ExcF(iMon)%IsOpen = .true.
  iDisk = 0
  call iDaFile(ExcF(iMon)%Lu,2,Hdr0,nHdr0,iDisk)
  if ((Hdr0(1) /= Magic) .or. (Hdr0(2) /= Version) .or. (Hdr0(3) /= 1)) then
    write(u6,*) ' Exc_IO: file '//FileName(iMon)//' is incomplete or of a different version.'
    write(u6,*) ' Repeat the RASSI run of this monomer (MONA/MONB).'
    call Quit_OnUserError()
  end if
  ExcF(iMon)%nState = Hdr0(4)
  ExcF(iMon)%nSlot = Hdr0(7)
  call mma_allocate(Hdr,nHdr0+3*ExcF(iMon)%nSlot,Label='ExcHdr')
  iDisk = 0
  call iDaFile(ExcF(iMon)%Lu,2,Hdr,size(Hdr),iDisk)
  call mma_allocate(ExcF(iMon)%Toc,3,ExcF(iMon)%nSlot,Label='ExcToc')
  ExcF(iMon)%Toc(:,:) = reshape(Hdr(nHdr0+1:),[3,ExcF(iMon)%nSlot])
  call mma_deallocate(Hdr)

end subroutine Open_Read

subroutine Write_Header(iMon,iComplete)

  integer(kind=iwp), intent(in) :: iMon, iComplete
  integer(kind=iwp) :: iDisk
  integer(kind=iwp), allocatable :: Hdr(:)

  call mma_allocate(Hdr,nHdr0+3*ExcF(iMon)%nSlot,Label='ExcHdr')
  Hdr(:) = 0
  Hdr(1) = Magic
  Hdr(2) = Version
  Hdr(3) = iComplete
  Hdr(4) = ExcF(iMon)%nState
  Hdr(5) = nSingle
  Hdr(6) = nPairKind
  Hdr(7) = ExcF(iMon)%nSlot
  Hdr(nHdr0+1:) = reshape(ExcF(iMon)%Toc(:,:),[3*ExcF(iMon)%nSlot])
  iDisk = 0
  call iDaFile(ExcF(iMon)%Lu,1,Hdr,size(Hdr),iDisk)
  if (iComplete == 0) ExcF(iMon)%iDiskEnd = iDisk
  call mma_deallocate(Hdr)

end subroutine Write_Header

subroutine Close_One(iMon,Own)

  integer(kind=iwp), intent(in) :: iMon
  logical(kind=iwp), intent(in) :: Own

  if (Own) call Write_Header(iMon,1)
  call DaClos(ExcF(iMon)%Lu)
  ExcF(iMon)%IsOpen = .false.
  if (allocated(ExcF(iMon)%Toc)) call mma_deallocate(ExcF(iMon)%Toc)

end subroutine Close_One

end module Exc_IO
