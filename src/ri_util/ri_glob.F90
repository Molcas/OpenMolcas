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

#include "intent.fh"

module RI_glob

use Data_Structures, only: Alloc1DArray_Type, Alloc1DiArray_Type, DSBA_Type
use Constants, only: Zero
use Definitions, only: wp, iwp

implicit none
private

integer(kind=iwp) :: iAdrCVec(8,8,2), iMP2prpt, iOff_Ymnij(8,5), iOffA(4,0:7), iOpt, ip_Chunk = 0, iRsv, iUHF, jbas_, klS, lbas_, &
                     Lu_A(0:7), Lu_Q(0:7), LuAVector(2), LuBVector(2), LuCVector(8,2), MxChVInShl, nAdens, nAuxVe, nAvec, &
                     nChOrb(0:7,5), nChV(0:7), nIJ1(8,8,2), nIJR(8,8,2), nJdens, nKdens, nKvec, nScreen, nSkal_Valence, nSO, &
                     nTask, NumAuxVec(8), nYmnij(8,5)
real(kind=wp) :: dmpK = Zero
logical(kind=iwp) :: DoCholExch, Timings_default
type(Alloc1DiArray_Type) :: Ymnij(5)
! in-core copy of the C-vector files LuCVector(jSym,iSO) (same addressing as the files), see
! CVec_Cache_Init; not allocated: the files are used
type(Alloc1DArray_Type) :: CVecMem(8,2)
type(DSBA_Type), target :: CMOi(5), DMLT(5)
integer(kind=iwp), allocatable :: iBDsh(:), iMap(:), iShij(:,:), iSSOff(:,:,:), nBasSh(:,:), ShlSO(:), SO2Ind(:), SOShl(:), &
                                  TskList(:)
real(kind=wp), allocatable :: A(:), AMP2(:,:), BMP2(:,:), Chunk(:)
real(kind=wp), allocatable, target :: BklK(:), CijK(:), CilK(:), Yij(:,:,:)

public :: A, AMP2, BklK, BMP2, Chunk, CijK, CilK, CMOi, DMLT, dmpK, DoCholExch, iAdrCVec, iBDsh, iMap, iMP2prpt, iOff_Ymnij, &
          iOffA, iOpt, ip_Chunk, iRsv, iShij, iSSOff, iUHF, jbas_, klS, lbas_, Lu_A, Lu_Q, LuAVector, LuBVector, LuCVector, &
          MxChVInShl, nAdens, nAuxVe, nAvec, nBasSh, nChOrb, nChV, nIJ1, nIJR, nJdens, nKdens, nKvec, nScreen, nSkal_Valence, nSO, &
          nTask, NumAuxVec, nYmnij, ShlSO, SO2Ind, SOShl, Timings_default, TskList, Yij, Ymnij
public :: CVec_Cache_Free, CVec_Cache_Init, CVec_Gather, CVec_Read, CVec_Write

contains

!***********************************************************************
subroutine CVec_Cache_Init(nSym,Expanded,OnDisk)
! Decides whether the C-vector files LuCVector(jSym,iSO) (the C_ij^K of the RI gradient, written by
! Mult_RijK_QKL) are kept in core (CVecMem, same addressing as the files) for the many small reads
! of the PGet* routines (CVec_Read), and fills the copy with the blocks that are final already.
! Called once by Drvg1_3Center_RI before the expansion of the totally symmetric blocks to square
! storage; those blocks are then stored by CVec_Write. The copy is only made if all files together
! take at most half of the available memory (mma_maxDBLE), the single decision point; otherwise a
! note is printed and the files are used as before. Freed by CVec_Cache_Free.
!   nSym     (in)  number of irreps
!   Expanded (in)  the blocks of the file jSym = 1 will be expanded to square storage (nIJR instead
!                  of nIJ1 elements per aux function) and written by CVec_Write
!   OnDisk   (in)  keep the files only (ALASKA keyword RIDIsk); results are identical

  use Symmetry_Info, only: Mul
  use stdalloc, only: mma_allocate, mma_maxDBLE
  use Definitions, only: u6

  integer(kind=iwp), intent(in) :: nSym
  logical(kind=iwp), intent(in) :: Expanded, OnDisk
  integer(kind=iwp) :: iAdr, iSO, iSym, jSym, lSym, nAvail, nLen(8,2), nTot, nW

  if ((.not. DoCholExch) .or. OnDisk) return
  nLen(:,:) = 0
  do iSO=1,nKvec
    do jSym=1,nSym
      do iSym=1,nSym
        lSym = Mul(iSym,jSym)
        ! final extent of the block (Mult_RijK_QKL writes nIJ1 per aux function)
        nW = nIJ1(iSym,lSym,iSO)
        if (Expanded .and. (jSym == 1)) nW = nIJR(iSym,lSym,iSO)
        if (nW > 0) nLen(jSym,iSO) = max(nLen(jSym,iSO),iAdrCVec(jSym,iSym,iSO)+nW*NumAuxVec(jSym))
      end do
    end do
  end do
  nTot = sum(nLen(1:nSym,1:nKvec))
  if (nTot == 0) return
  call mma_maxDBLE(nAvail)
  if (2*nTot > nAvail) then
    write(u6,'(A,I12,A)') ' Note: the C vectors (',nTot,' words) are read from disk; the in-core copy needs at most half'
    write(u6,'(A,I12,A)') '       of the',nAvail,' words available'
    return
  end if
  do iSO=1,nKvec
    do jSym=1,nSym
      if (nLen(jSym,iSO) == 0) cycle
      call mma_allocate(CVecMem(jSym,iSO)%A,nLen(jSym,iSO),Label='CVecMem')
      ! the expanded blocks come from CVec_Write, the others are final on the file
      if (.not. (Expanded .and. (jSym == 1))) then
        iAdr = 0
        call dDaFile(LuCVector(jSym,iSO),2,CVecMem(jSym,iSO)%A,nLen(jSym,iSO),iAdr)
      end if
    end do
  end do

end subroutine CVec_Cache_Init

!***********************************************************************
subroutine CVec_Write(jSym,iSO,Buf,n,iAdr)
! Stores Buf(1:n) as the C vectors of file LuCVector(jSym,iSO) at the disk address iAdr and advances
! iAdr by n, as dDaFile(LuCVector(jSym,iSO),1,Buf,n,iAdr): into the in-core copy CVecMem if it is
! kept (CVec_Cache_Init), else onto the file.
!   jSym, iSO, n (in); Buf (in) n elements, declared _IN_ because dDaFile's buffer is inout
!   (one argument for reading and writing); iAdr (inout)

  integer(kind=iwp), intent(in) :: jSym, iSO, n
  real(kind=wp), intent(_IN_) :: Buf(n)
  integer(kind=iwp), intent(inout) :: iAdr

  if (allocated(CVecMem(jSym,iSO)%A)) then
    if (iAdr+n > size(CVecMem(jSym,iSO)%A)) call SysAbendMsg('CVec_Write','C-vector cache overflow', &
                                                             'write beyond the final extent of the C vectors')
    CVecMem(jSym,iSO)%A(iAdr+1:iAdr+n) = Buf(:)
    iAdr = iAdr+n
  else
    call dDaFile(LuCVector(jSym,iSO),1,Buf,n,iAdr)
  end if

end subroutine CVec_Write

!***********************************************************************
subroutine CVec_Cache_Free()
! Frees the in-core copy of the C-vector files (if any).

  use stdalloc, only: mma_deallocate

  integer(kind=iwp) :: iSO, jSym

  do iSO=1,size(CVecMem,2)
    do jSym=1,size(CVecMem,1)
      if (allocated(CVecMem(jSym,iSO)%A)) call mma_deallocate(CVecMem(jSym,iSO)%A)
    end do
  end do

end subroutine CVec_Cache_Free

!***********************************************************************
subroutine CVec_Read(jSym,iSO,Buf,n,iAdr)
! Reads n elements of the C vectors of file LuCVector(jSym,iSO) at the disk address iAdr into
! Buf(1:n) and advances iAdr by n, as dDaFile(LuCVector(jSym,iSO),2,Buf,n,iAdr): from the in-core
! copy CVecMem if it is kept (CVec_Cache_Init), else from the file.
!   jSym, iSO, n (in); Buf (out) at least n elements; iAdr (inout)

  integer(kind=iwp), intent(in) :: jSym, iSO, n
  real(kind=wp), intent(out) :: Buf(n)
  integer(kind=iwp), intent(inout) :: iAdr

  if (allocated(CVecMem(jSym,iSO)%A)) then
    ! the expanded blocks exist only in the copy: a read beyond it is an error, not a file read
    if (iAdr+n > size(CVecMem(jSym,iSO)%A)) call SysAbendMsg('CVec_Read','C-vector cache overflow', &
                                                             'read beyond the in-core copy of the C vectors')
    Buf(:) = CVecMem(jSym,iSO)%A(iAdr+1:iAdr+n)
    iAdr = iAdr+n
  else
    call dDaFile(LuCVector(jSym,iSO),2,Buf,n,iAdr)
  end if

end subroutine CVec_Read

!***********************************************************************
subroutine CVec_Gather(nI,iMO,NumI,nJ,jMO,NumJ,nAux,CijK,CilK)
! Keeps only the C_ij^K of the orbitals that passed the prescreening, packed contiguously:
!   CijK(i+nI*(j-1)+nI*nJ*(K-1)) <- CijK(iMO(i)+NumI*(jMO(j)-1)+NumI*NumJ*(K-1)),
!   i = 1..nI, j = 1..nJ, K = 1..nAux
! (on entry CijK holds the full NumI x NumJ blocks of nAux aux functions, on exit the packed
! nI x nJ ones). A pure copy, through CilK as scratch.
!   nI, NumI, nJ, NumJ, nAux (in); iMO(nI), jMO(nJ) (in) orbital indices (1..NumI, 1..NumJ)
!   CijK (inout) NumI*NumJ*nAux elements; CilK (out) scratch, nI*nJ*nAux elements

  integer(kind=iwp), intent(in) :: nI, iMO(nI), NumI, nJ, jMO(nJ), NumJ, nAux
  real(kind=wp), intent(inout) :: CijK(NumI*NumJ*nAux)
  real(kind=wp), intent(out) :: CilK(nI*nJ*nAux)
  integer(kind=iwp) :: i, ij, j, jOff, K

  ij = 0
  do K=1,nAux
    do j=1,nJ
      jOff = NumI*(jMO(j)-1)+NumI*NumJ*(K-1)
      do i=1,nI
        ij = ij+1
        CilK(ij) = CijK(iMO(i)+jOff)
      end do
    end do
  end do
  CijK(1:nI*nJ*nAux) = CilK(:)

end subroutine CVec_Gather

end module RI_glob
