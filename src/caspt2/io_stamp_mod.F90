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

module IO_Stamp_Mod
! Per-phase I/O counters of the CASPT2 module (profiling only, no effect on results). They are printed only at
! print level VERBOSE and report the data read and written by this process (read/write system calls, i.e.
! including data served from the page cache), taken from /proc/self/io (Linux). Where that file is not
! available nothing is printed and nothing else happens. Each line also gives the number of case-H (BJAI) blocks
! read and written with RHS_READ and RHS_SAVE in that phase (IO_Count_H), to check the direct-H option.

use, intrinsic :: iso_fortran_env, only: int64
use Definitions, only: wp, iwp, u6

implicit none
private

! Bytes in a GB
real(kind=wp), parameter :: GB = 1.0e9_wp
! rchar and wchar of /proc/self/io at the previous call (-1: no previous call)
integer(kind=int64) :: R0 = -1, W0 = -1
integer(kind=iwp) :: nHRead = 0, nHWrite = 0
! Case-H blocks read and written in the whole run (not reset by IO_Stamp)
integer(kind=iwp), protected :: nHTotal = 0

public :: IO_Count_H, IO_Stamp, nHTotal

contains

subroutine IO_Stamp(Label)
  ! Print the bytes read and written since the previous call, labelled with the phase that just ended.
  ! Label  in  name of the phase (at most 32 characters are printed)

  use caspt2_global, only: iPrGlb
  use PrintLevel, only: VERBOSE

  character(len=*), intent(in) :: Label
  integer(kind=int64) :: R, W
  integer(kind=iwp) :: iErr, Lu
  logical(kind=iwp) :: Is_Error
  character(len=80) :: Line
  integer(kind=iwp), external :: isFreeUnit

  if (iPrGlb < VERBOSE) return
  R = -1
  W = -1
  Lu = isFreeUnit(21)
  call molcas_open_ext2(Lu,'/proc/self/io','sequential','formatted',iErr,.false.,1,'old',Is_Error)
  if (Is_Error) return
  do
    read(Lu,'(a)',iostat=iErr) Line
    if (iErr /= 0) exit
    if (Line(1:6) == 'rchar:') read(Line(7:),*,iostat=iErr) R
    if (Line(1:6) == 'wchar:') read(Line(7:),*,iostat=iErr) W
  end do
  close(Lu)
  if ((R < 0) .or. (W < 0)) return
  if (R0 >= 0) write(u6,'(1x,a,a32,a,f10.3,a,f10.3,a,i0,a,i0)') 'I/O stamp: ',Label,' read',real(R-R0,kind=wp)/GB, &
    ' GB, written',real(W-W0,kind=wp)/GB,' GB; case-H blocks read ',nHRead,', written ',nHWrite
  R0 = R
  W0 = W
  nHRead = 0
  nHWrite = 0

end subroutine IO_Stamp

subroutine IO_Count_H(iCase,IsWrite)
  ! Count one block of an RHS vector read from or written to disk, if it belongs to case H.
  ! iCase    in  case of the block
  ! IsWrite  in  .true. for a write (RHS_SAVE), .false. for a read (RHS_READ)

  use EQSOLV, only: iCaseH1, iCaseH2

  integer(kind=iwp), intent(in) :: iCase
  logical(kind=iwp), intent(in) :: IsWrite

  if ((iCase /= iCaseH1) .and. (iCase /= iCaseH2)) return
  nHTotal = nHTotal+1
  if (IsWrite) then
    nHWrite = nHWrite+1
  else
    nHRead = nHRead+1
  end if

end subroutine IO_Count_H

end module IO_Stamp_Mod
