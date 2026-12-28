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

!> The runfile data that MCLR leaves for ALASKA after an SA gradient or NAC
!> response ("relaxation set"), kept for several targets at once.
!>
!> With an RLXRoot list, MCLR solves the responses of all gradients and
!> nonadiabatic couplings of the listed roots in one run (MCLR_Multi) and
!> writes the set of every target to the file MCLRSETS. A later ALASKA call
!> for one of these targets loads its set onto the runfile (RS_Load) and
!> does not start MCLR again.
!>
!> The file belongs to one wave function at one geometry. Its key is the
!> runfile data that define them, copied bitwise: the orbitals ('Last
!> orbitals'), the state energies ('Last energies') and the coordinates
!> ('Unique Coordinates'). A set is used only if the key matches exactly, so
!> a new geometry or wave function (geometry loops, MD) never finds an old set.
!>
!> File layout (direct access, records in this order):
!>   nKey, Key(nKey), nSet,
!>   per set: Tag(3), then for every label of Labels: n, Data(n)
!> Tag = (0, root, 0) for the gradient of a root and (1, I, J) for the NAC
!> of the roots I and J (root numbers, as on the runfile).
module Relax_Sets

use stdalloc, only: mma_allocate, mma_deallocate
use Definitions, only: wp, iwp

implicit none
private

!> the runfile arrays of one set: what RHS_SA/RHS_NAC and Out_Pt2 write and ALASKA reads
integer(kind=iwp), parameter :: nLabels = 9
character(len=8), parameter :: Labels(nLabels) = ['D1mo    ','P2mo    ','FockOcc ','DLMO    ','PLMO    ','DLAO    ', &
                                                  'LCMO    ','D1aoVar ','D1ao-   ']
!> the runfile arrays that make up the key
integer(kind=iwp), parameter :: nKeyLabels = 3
character(len=20), parameter :: KeyLabels(nKeyLabels) = ['Last orbitals       ','Last energies       ', &
                                                         'Unique Coordinates  ']
character(len=8), parameter :: FName = 'MCLRSETS'
!> next free disk address and number of sets while MCLR writes the file
integer(kind=iwp) :: iDiskN = 0, iDiskW = 0, nSetW = 0

public :: RS_Begin, RS_End, RS_Load, RS_Put

contains

!> The key of the current wave function and geometry.
!> @param[out] Key  allocated here: the key arrays one after the other
subroutine RS_Key(Key)
  real(kind=wp), allocatable, intent(out) :: Key(:)
  integer(kind=iwp) :: i, iOff, n, nTot
  logical(kind=iwp) :: Found
  nTot = 0
  do i=1,nKeyLabels
    call Qpg_dArray(trim(KeyLabels(i)),Found,n)
    if (Found) nTot = nTot+n
  end do
  call mma_allocate(Key,nTot,Label='RS_Key')
  iOff = 0
  do i=1,nKeyLabels
    call Qpg_dArray(trim(KeyLabels(i)),Found,n)
    if ((.not. Found) .or. (n == 0)) cycle
    call Get_dArray(trim(KeyLabels(i)),Key(iOff+1:iOff+n),n)
    iOff = iOff+n
  end do
end subroutine RS_Key

!> MCLR: start a new file with the key of the current wave function.
subroutine RS_Begin()
  integer(kind=iwp) :: Lu, nKey(1), nS(1)
  real(kind=wp), allocatable :: Key(:)
  call RS_Key(Key)
  Lu = 21
  call DaName(Lu,FName)
  iDiskW = 0
  nKey(1) = size(Key,kind=iwp)
  call iDaFile(Lu,1,nKey,1,iDiskW)
  call dDaFile(Lu,1,Key,nKey(1),iDiskW)
  ! the number of sets, rewritten by RS_End
  iDiskN = iDiskW
  nSetW = 0
  nS(1) = 0
  call iDaFile(Lu,1,nS,1,iDiskW)
  call DaClos(Lu)
  call mma_deallocate(Key)
end subroutine RS_Begin

!> MCLR: append the set of one target, as it is on the runfile now.
!> @param[in] Tag  (0, root, 0) gradient, (1, I, J) NAC; root numbers
subroutine RS_Put(Tag)
  integer(kind=iwp), intent(in) :: Tag(3)
  integer(kind=iwp) :: i, Lu, n(1), TagW(3)
  logical(kind=iwp) :: Found
  real(kind=wp), allocatable :: A(:)
  Lu = 21
  call DaName(Lu,FName)
  TagW(:) = Tag(:)
  call iDaFile(Lu,1,TagW,3,iDiskW)
  do i=1,nLabels
    call Qpg_dArray(trim(Labels(i)),Found,n(1))
    if (.not. Found) n(1) = 0
    ! D1ao- belongs to NACs only; an old one on the runfile is not part of a gradient set
    if ((Labels(i) == 'D1ao-') .and. (Tag(1) == 0)) n(1) = 0
    call iDaFile(Lu,1,n,1,iDiskW)
    if (n(1) > 0) then
      call mma_allocate(A,n(1),Label='RS_A')
      call Get_dArray(trim(Labels(i)),A,n(1))
      call dDaFile(Lu,1,A,n(1),iDiskW)
      call mma_deallocate(A)
    end if
  end do
  nSetW = nSetW+1
  call DaClos(Lu)
end subroutine RS_Put

!> MCLR: write the number of sets (the file is complete).
subroutine RS_End()
  integer(kind=iwp) :: iDisk, Lu, nS(1)
  Lu = 21
  call DaName(Lu,FName)
  iDisk = iDiskN
  nS(1) = nSetW
  call iDaFile(Lu,1,nS,1,iDisk)
  call DaClos(Lu)
end subroutine RS_End

!> ALASKA: put the set of a target on the runfile, if the file has it for
!> the current wave function and geometry.
!> @param[in]  Tag    (0, root, 0) gradient, (1, I, J) NAC; root numbers
!> @param[out] Found  the set was there and is now on the runfile
subroutine RS_Load(Tag,Found)
  integer(kind=iwp), intent(in) :: Tag(3)
  logical(kind=iwp), intent(out) :: Found
  integer(kind=iwp) :: i, iDisk, iSet, Lu, n(1), nKey(1), nS(1), TagR(3)
  logical(kind=iwp) :: Exists
  real(kind=wp), allocatable :: A(:), Key(:), KeyOld(:)
  Found = .false.
  call f_Inquire(FName,Exists)
  if (.not. Exists) return
  call RS_Key(Key)
  if (size(Key,kind=iwp) == 0) then
    call mma_deallocate(Key)
    return
  end if
  Lu = 21
  call DaName(Lu,FName)
  iDisk = 0
  call iDaFile(Lu,2,nKey,1,iDisk)
  if (nKey(1) == size(Key,kind=iwp)) then
    call mma_allocate(KeyOld,nKey(1),Label='RS_KeyOld')
    call dDaFile(Lu,2,KeyOld,nKey(1),iDisk)
    ! bitwise: the same wave function at the same geometry
    if (all(transfer(KeyOld,[0_iwp]) == transfer(Key,[0_iwp]))) then
      call iDaFile(Lu,2,nS,1,iDisk)
      do iSet=1,nS(1)
        call iDaFile(Lu,2,TagR,3,iDisk)
        Found = all(TagR(:) == Tag(:))
        do i=1,nLabels
          call iDaFile(Lu,2,n,1,iDisk)
          if (n(1) == 0) cycle
          call mma_allocate(A,n(1),Label='RS_A')
          call dDaFile(Lu,2,A,n(1),iDisk)
          if (Found) call Put_dArray(trim(Labels(i)),A,n(1))
          call mma_deallocate(A)
        end do
        if (Found) exit
      end do
    end if
    call mma_deallocate(KeyOld)
  end if
  call DaClos(Lu)
  call mma_deallocate(Key)
end subroutine RS_Load

end module Relax_Sets
