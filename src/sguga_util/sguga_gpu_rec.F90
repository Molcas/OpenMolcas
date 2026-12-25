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

!> SGUGA: recording of the block operations of SG_Epq_Psi (a plan), for an
!> executor outside the CPU loops (the CUDA executor of sguga_cuda.cu).
!>
!> While SG_Rec_On is set, SG_Epq_Psi does not touch the CI and sigma
!> vectors: every block operation it would do is appended to the plan as one
!> record (SG_Rec_Add). The operations depend only on the graph, the CSF
!> symmetry and the orbital pair, so a plan is recorded once and executed for
!> any vectors. SG_Epq_Psi still sorts the coupling blocks it meets (as in a
!> normal call), so the plan refers to the coupling table as it stays.
!>
!> A record (Rec_I(:,k), Rec_R(k)):
!>   1  kind: SG_Rec_Col, SG_Rec_Row, SG_Rec_Cross, SG_Rec_DiagU, SG_Rec_DiagL
!>   2  item: the caller's label of the operation (SG_Rec_Item when added),
!>      e.g. the orbital pair whose column of D the operation writes
!>   3  offset of the input block in the input vector (0-based)
!>   4  offset of the output block in the output vector (0-based)
!>   5,6  rows, columns of the input block
!>   7,8  rows, columns of the output block
!>   9,10 offset (0-based) and number of the couplings in ICoup
!>   11 1 if the walk indices are swapped (source ICoup(2,:), target ICoup(1,:)),
!>      else 0 (source ICoup(1,:), target ICoup(2,:))
!>   12,13 offset and number of the couplings of the second (column) stage of a
!>      crossing operation (the first, row stage uses 9,10, unit scale)
!>   14 offset (0-based) of the row (DiagU) or column (DiagL) factors in Rec_F
!>   Rec_R: the scale CPQ
!> Col:   Out(:,t) += CPQ V In(:,s) for the couplings (s,t,V)
!> Row:   Out(t,:) += CPQ V In(s,:)
!> Cross: T(t,:) = sum V In(s,:) (first couplings, T of rows 7 and columns 6),
!>        then Out(:,t) += CPQ V T(:,s) (second couplings)
!> DiagU: Out(i,:) += F(i) In(i,:);  DiagL: Out(:,j) += F(j) In(:,j)
module SGUGA_GPU_Rec

use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Zero
use Definitions, only: wp, iwp

implicit none
private

integer(kind=iwp), parameter :: SG_Rec_Col = 1, SG_Rec_Row = 2, SG_Rec_Cross = 3, SG_Rec_DiagU = 4, SG_Rec_DiagL = 5, &
                                SG_Rec_nI = 14

integer(kind=iwp) :: SG_Rec_Item = 0, SG_Rec_n = 0, SG_Rec_nF = 0
logical(kind=iwp) :: SG_Rec_On = .false.
integer(kind=iwp), allocatable :: SG_Rec_I(:,:)
real(kind=wp), allocatable :: SG_Rec_F(:), SG_Rec_R(:)

public :: SG_Rec_Add, SG_Rec_Add_Fac, SG_Rec_Begin, SG_Rec_Col, SG_Rec_Cross, SG_Rec_DiagL, SG_Rec_DiagU, SG_Rec_End, SG_Rec_F, &
          SG_Rec_I, SG_Rec_Item, SG_Rec_n, SG_Rec_nF, SG_Rec_nI, SG_Rec_On, SG_Rec_R, SG_Rec_Replay, SG_Rec_Row

contains

!> Start a plan: SG_Epq_Psi records from now on.
subroutine SG_Rec_Begin()
  SG_Rec_n = 0
  SG_Rec_nF = 0
  SG_Rec_Item = 0
  if (.not. allocated(SG_Rec_I)) then
    call mma_allocate(SG_Rec_I,SG_Rec_nI,1024,Label='SG_Rec_I')
    call mma_allocate(SG_Rec_R,1024,Label='SG_Rec_R')
  end if
  if (.not. allocated(SG_Rec_F)) call mma_allocate(SG_Rec_F,1024,Label='SG_Rec_F')
  SG_Rec_On = .true.
end subroutine SG_Rec_Begin

!> Stop recording; with Free, release the plan arrays as well (after the
!> caller has handed the plan on).
subroutine SG_Rec_End(Free)
  logical(kind=iwp), intent(in) :: Free
  SG_Rec_On = .false.
  if (Free) then
    call mma_deallocate(SG_Rec_I,safe='*')
    call mma_deallocate(SG_Rec_R,safe='*')
    call mma_deallocate(SG_Rec_F,safe='*')
    SG_Rec_n = 0
    SG_Rec_nF = 0
  end if
end subroutine SG_Rec_End

!> Append one record (see the module description).
subroutine SG_Rec_Add(iKind,InOff,OutOff,nRIn,nCIn,nROut,nCOut,LICP,NCP,Swap,LICP2,NCP2,CPQ)
  integer(kind=iwp), intent(in) :: iKind, InOff, OutOff, nRIn, nCIn, nROut, nCOut, LICP, NCP, LICP2, NCP2
  logical(kind=iwp), intent(in) :: Swap
  real(kind=wp), intent(in) :: CPQ
  integer(kind=iwp) :: n
  integer(kind=iwp), allocatable :: TI(:,:)
  real(kind=wp), allocatable :: TR(:)

  if (SG_Rec_n == size(SG_Rec_R,kind=iwp)) then
    n = 2*SG_Rec_n
    call mma_allocate(TI,SG_Rec_nI,n,Label='SG_Rec_TI')
    call mma_allocate(TR,n,Label='SG_Rec_TR')
    TI(:,1:SG_Rec_n) = SG_Rec_I(:,1:SG_Rec_n)
    TR(1:SG_Rec_n) = SG_Rec_R(1:SG_Rec_n)
    call mma_deallocate(SG_Rec_I)
    call mma_deallocate(SG_Rec_R)
    call move_alloc(TI,SG_Rec_I)
    call move_alloc(TR,SG_Rec_R)
  end if
  SG_Rec_n = SG_Rec_n+1
  n = SG_Rec_n
  SG_Rec_I(1,n) = iKind
  SG_Rec_I(2,n) = SG_Rec_Item
  SG_Rec_I(3,n) = InOff
  SG_Rec_I(4,n) = OutOff
  SG_Rec_I(5,n) = nRIn
  SG_Rec_I(6,n) = nCIn
  SG_Rec_I(7,n) = nROut
  SG_Rec_I(8,n) = nCOut
  SG_Rec_I(9,n) = LICP
  SG_Rec_I(10,n) = NCP
  SG_Rec_I(11,n) = merge(1,0,Swap)
  SG_Rec_I(12,n) = LICP2
  SG_Rec_I(13,n) = NCP2
  SG_Rec_I(14,n) = SG_Rec_nF
  SG_Rec_R(n) = CPQ
end subroutine SG_Rec_Add

!> Append the factors of the last (diagonal) record to the factor pool.
subroutine SG_Rec_Add_Fac(n,F)
  integer(kind=iwp), intent(in) :: n
  real(kind=wp), intent(in) :: F(n)
  real(kind=wp), allocatable :: TF(:)

  if (SG_Rec_nF+n > size(SG_Rec_F,kind=iwp)) then
    call mma_allocate(TF,max(2*size(SG_Rec_F,kind=iwp),SG_Rec_nF+n),Label='SG_Rec_TF')
    TF(1:SG_Rec_nF) = SG_Rec_F(1:SG_Rec_nF)
    call mma_deallocate(SG_Rec_F)
    call move_alloc(TF,SG_Rec_F)
  end if
  SG_Rec_F(SG_Rec_nF+1:SG_Rec_nF+n) = F(:)
  SG_Rec_nF = SG_Rec_nF+n
end subroutine SG_Rec_Add_Fac

!> Execute the records of item Item of the plan on the CPU: Out += (the
!> operations of the item) In, with the coupling table (ICoup, VTab) of the
!> recording. The reference executor of the plans (the device executor of
!> sguga_cuda.cu does the same operations), for the checks. OK = .false.:
!> a record points outside the vectors or the coupling table (as the device
!> executor, which refuses such a plan); Out is then incomplete.
subroutine SG_Rec_Replay(Item,ICoup,nICoup,VTab,nVTab,In,nIn,Out,nOut,OK)
  integer(kind=iwp), intent(in) :: Item, nICoup, ICoup(3,nICoup), nVTab, nIn, nOut
  real(kind=wp), intent(in) :: VTab(nVTab), In(nIn)
  real(kind=wp), intent(inout) :: Out(nOut)
  logical(kind=iwp), intent(out) :: OK
  ! r, j: the source and target of a coupling (row or column)
  integer(kind=iwp) :: c, iIn, iOut, j, k, nCI, nCO, nRI, nRO, r
  real(kind=wp) :: CPQ
  real(kind=wp), allocatable :: T(:)

  OK = .false.
  do k=1,SG_Rec_n
    if (SG_Rec_I(2,k) /= Item) cycle
    iIn = SG_Rec_I(3,k)
    iOut = SG_Rec_I(4,k)
    nRI = SG_Rec_I(5,k)
    nCI = SG_Rec_I(6,k)
    nRO = SG_Rec_I(7,k)
    nCO = SG_Rec_I(8,k)
    CPQ = SG_Rec_R(k)
    ! the blocks inside the vectors, the couplings inside the table
    if ((iIn < 0) .or. (iIn+nRI*nCI > nIn) .or. (iOut < 0) .or. (iOut+nRO*nCO > nOut)) return
    ! the (first) stage: columns (Col) or rows (Row, Cross); the second stage
    ! of Cross: columns of T (nCI) to columns of Out (nCO)
    if (SG_Rec_I(1,k) == SG_Rec_Col) then
      if (.not. Cpl_Range(SG_Rec_I(9,k),SG_Rec_I(10,k),SG_Rec_I(11,k),nCI,nCO,ICoup,nICoup,nVTab)) return
    else if ((SG_Rec_I(1,k) == SG_Rec_Row) .or. (SG_Rec_I(1,k) == SG_Rec_Cross)) then
      if (.not. Cpl_Range(SG_Rec_I(9,k),SG_Rec_I(10,k),SG_Rec_I(11,k),nRI,nRO,ICoup,nICoup,nVTab)) return
    end if
    if (SG_Rec_I(1,k) == SG_Rec_Cross) then
      if (.not. Cpl_Range(SG_Rec_I(12,k),SG_Rec_I(13,k),SG_Rec_I(11,k),nCI,nCO,ICoup,nICoup,nVTab)) return
    end if
    if ((SG_Rec_I(1,k) == SG_Rec_DiagU) .and. (SG_Rec_I(14,k)+nRO > SG_Rec_nF)) return
    if ((SG_Rec_I(1,k) == SG_Rec_DiagL) .and. (SG_Rec_I(14,k)+nCO > SG_Rec_nF)) return
    select case (SG_Rec_I(1,k))
      case (SG_Rec_Col)
        ! Out(:,t) += CPQ V In(:,s)
        do c=SG_Rec_I(9,k)+1,SG_Rec_I(9,k)+SG_Rec_I(10,k)
          r = merge(ICoup(2,c),ICoup(1,c),SG_Rec_I(11,k) == 1)
          j = merge(ICoup(1,c),ICoup(2,c),SG_Rec_I(11,k) == 1)
          Out(iOut+(j-1)*nRO+1:iOut+j*nRO) = Out(iOut+(j-1)*nRO+1:iOut+j*nRO)+CPQ*VTab(ICoup(3,c))*In(iIn+(r-1)*nRI+1:iIn+r*nRI)
        end do
      case (SG_Rec_Row)
        ! Out(t,:) += CPQ V In(s,:)
        do c=SG_Rec_I(9,k)+1,SG_Rec_I(9,k)+SG_Rec_I(10,k)
          r = merge(ICoup(2,c),ICoup(1,c),SG_Rec_I(11,k) == 1)
          j = merge(ICoup(1,c),ICoup(2,c),SG_Rec_I(11,k) == 1)
          Out(iOut+j:iOut+(nCO-1)*nRO+j:nRO) = Out(iOut+j:iOut+(nCO-1)*nRO+j:nRO)+ &
                                               CPQ*VTab(ICoup(3,c))*In(iIn+r:iIn+(nCI-1)*nRI+r:nRI)
        end do
      case (SG_Rec_Cross)
        ! T(t,:) = sum V In(s,:), then Out(:,t) += CPQ V T(:,s)
        call mma_allocate(T,max(1,nRO*nCI),Label='SG_Rec_T')
        T(:) = Zero
        do c=SG_Rec_I(9,k)+1,SG_Rec_I(9,k)+SG_Rec_I(10,k)
          r = merge(ICoup(2,c),ICoup(1,c),SG_Rec_I(11,k) == 1)
          j = merge(ICoup(1,c),ICoup(2,c),SG_Rec_I(11,k) == 1)
          T(j:(nCI-1)*nRO+j:nRO) = T(j:(nCI-1)*nRO+j:nRO)+VTab(ICoup(3,c))*In(iIn+r:iIn+(nCI-1)*nRI+r:nRI)
        end do
        do c=SG_Rec_I(12,k)+1,SG_Rec_I(12,k)+SG_Rec_I(13,k)
          r = merge(ICoup(2,c),ICoup(1,c),SG_Rec_I(11,k) == 1)
          j = merge(ICoup(1,c),ICoup(2,c),SG_Rec_I(11,k) == 1)
          Out(iOut+(j-1)*nRO+1:iOut+j*nRO) = Out(iOut+(j-1)*nRO+1:iOut+j*nRO)+CPQ*VTab(ICoup(3,c))*T((r-1)*nRO+1:r*nRO)
        end do
        call mma_deallocate(T)
      case (SG_Rec_DiagU)
        ! Out(i,:) += CPQ F(i) In(i,:)
        do j=1,nCO
          Out(iOut+(j-1)*nRO+1:iOut+j*nRO) = Out(iOut+(j-1)*nRO+1:iOut+j*nRO)+ &
                                             CPQ*SG_Rec_F(SG_Rec_I(14,k)+1:SG_Rec_I(14,k)+nRO)*In(iIn+(j-1)*nRO+1:iIn+j*nRO)
        end do
      case (SG_Rec_DiagL)
        ! Out(:,j) += CPQ F(j) In(:,j)
        do j=1,nCO
          Out(iOut+(j-1)*nRO+1:iOut+j*nRO) = Out(iOut+(j-1)*nRO+1:iOut+j*nRO)+ &
                                             CPQ*SG_Rec_F(SG_Rec_I(14,k)+j)*In(iIn+(j-1)*nRO+1:iIn+j*nRO)
        end do
      case default
        return
    end select
  end do
  OK = .true.

end subroutine SG_Rec_Replay

!> Are the couplings L+1..L+N in the table (ICoup, nVTab values), with the
!> sources in 1..nS and the targets in 1..nT (iSwap: see the records)?
function Cpl_Range(L,N,iSwap,nS,nT,ICoup,nICoup,nVTab) result(Good)
  integer(kind=iwp), intent(in) :: L, N, iSwap, nS, nT, nICoup, ICoup(3,nICoup), nVTab
  logical(kind=iwp) :: Good
  integer(kind=iwp) :: c, iS, iT
  Good = .false.
  if ((L < 0) .or. (N < 0) .or. (L+N > nICoup)) return
  do c=L+1,L+N
    iS = merge(ICoup(2,c),ICoup(1,c),iSwap == 1)
    iT = merge(ICoup(1,c),ICoup(2,c),iSwap == 1)
    if ((iS < 1) .or. (iS > nS) .or. (iT < 1) .or. (iT > nT) .or. (ICoup(3,c) < 1) .or. (ICoup(3,c) > nVTab)) return
  end do
  Good = .true.
end function Cpl_Range

end module SGUGA_GPU_Rec
