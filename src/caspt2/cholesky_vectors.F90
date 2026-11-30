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
! Copyright (C) Steven Vancoillie (?)                                  *
!               2021,2026, Yoshio Nishimoto                            *
!***********************************************************************

module Cholesky_Vectors

! Read, write, gather, and scatter the transformed Cholesky vectors (k/q types: 1 = inactive, 2 = active, 3 = virtual)
! Get_Cholesky_Vectors    : read Cholesky vectors from LUDRA
! Get_Cholesky_VectorsD   : read derivative of Cholesky vectors from LUCDER
! Put_Cholesky_VectorsD   : write derivative of Cholesky vectors to LUCDER

! For parallel
! Gather_Cholesky_Vectors : gather the local vectors of all processes
! Scatter_Cholesky_Vectors: sum the vectors over the processes and scatter them to their owners

use CHOVEC_IO, only: IDLOC_CHOGROUP, NPQ_CHOTYPE, NVLOC_CHOBATCH
#ifdef _MOLCAS_MPP_
use, intrinsic :: iso_c_binding, only: c_int
use allgather_wrapper, only: allgather
use GA_Wrapper, only: GA_NNodes, GA_NodeId
use MPI_Wrapper, only: MPI_COMM_WORLD, MPI_REAL8, MPI_Reduce_Scatter, MPI_SUM
#endif
use caspt2_global, only: LUDRA
use caspt2_module, only: NSYM
#ifdef _MOLCAS_MPP_
use stdalloc, only: mma_allocate, mma_deallocate
#endif
use Definitions, only: wp, iwp
#ifdef _MOLCAS_MPP_
use Definitions, only: u6, MPIInt, RtoB
#endif

implicit none
private

integer(kind=iwp), parameter :: LUCDER = 63 ! tentative
#ifdef _MOLCAS_MPP_
! MAXRECV: largest element count whose byte size fits in a C int
integer(kind=iwp), parameter :: MAXRECV = (huge(1_c_int)-mod(int(huge(1_c_int),kind=iwp),RtoB))/RtoB
#endif

public :: Get_Cholesky_Vectors, Get_Cholesky_VectorsD, Put_Cholesky_VectorsD
#ifdef _MOLCAS_MPP_
public :: Gather_Cholesky_Vectors, Scatter_Cholesky_Vectors
#endif

contains

!-----------------------------------------------------------------------

function Cho_Case(ITK,ITQ) result(ICASE)

  integer(kind=iwp) :: ICASE
  integer(kind=iwp), intent(in) :: ITK, ITQ

  ! ugly hack to convert separate k/q orbital types into a specific case
  ICASE = ITK*ITQ
  if (ICASE == 3) then
    ICASE = 4
  else
    ICASE = ICASE/2
  end if

end function Cho_Case

!-----------------------------------------------------------------------

subroutine Cho_Vectors_IO(LU,MODE,ITK,ITQ,JSYM,Array,mArray,nArray,IBSTA,IBEND)

  integer(kind=iwp), intent(in) :: LU, MODE, ITK, ITQ, JSYM, mArray, IBSTA, IBEND
  real(kind=wp), intent(inout) :: Array(mArray)
  integer(kind=iwp), intent(out) :: nArray
  integer(kind=iwp) :: IB, ICASE, IDISK, ISYK, LKETSM, NKETSM, NQK, NV

  ! MODE = 1: write, MODE = 2: read, on unit LU

  ICASE = Cho_Case(ITK,ITQ)
  LKETSM = 1
  do ISYK=1,NSYM
    NQK = NPQ_CHOTYPE(ICASE,ISYK,JSYM)
    if (NQK == 0) cycle
    do IB=IBSTA,IBEND
      NV = NVLOC_CHOBATCH(IB)
      NKETSM = NQK*NV
      IDISK = IDLOC_CHOGROUP(ICASE,ISYK,JSYM,IB)
      call DDAFILE(LU,MODE,Array(LKETSM),NKETSM,IDISK)
      LKETSM = LKETSM+NKETSM
    end do
  end do
  nArray = LKETSM-1

end subroutine Cho_Vectors_IO

!-----------------------------------------------------------------------

subroutine Get_Cholesky_Vectors(ITK,ITQ,JSYM,Array,mArray,nArray,IBSTA,IBEND)

  integer(kind=iwp), intent(in) :: ITK, ITQ, JSYM, mArray, IBSTA, IBEND
  real(kind=wp), intent(out) :: Array(mArray)
  integer(kind=iwp), intent(out) :: nArray

  call Cho_Vectors_IO(LUDRA,2,ITK,ITQ,JSYM,Array,mArray,nArray,IBSTA,IBEND)

end subroutine Get_Cholesky_Vectors

!-----------------------------------------------------------------------

subroutine Get_Cholesky_VectorsD(ITK,ITQ,JSYM,Array,mArray,nArray,IBSTA,IBEND)

  integer(kind=iwp), intent(in) :: ITK, ITQ, JSYM, mArray, IBSTA, IBEND
  real(kind=wp), intent(out) :: Array(mArray)
  integer(kind=iwp), intent(out) :: nArray

  call Cho_Vectors_IO(LUCDER,2,ITK,ITQ,JSYM,Array,mArray,nArray,IBSTA,IBEND)

end subroutine Get_Cholesky_VectorsD

!-----------------------------------------------------------------------

subroutine Put_Cholesky_VectorsD(ITK,ITQ,JSYM,Array,mArray,nArray,IBSTA,IBEND)

  integer(kind=iwp), intent(in) :: ITK, ITQ, JSYM, mArray, IBSTA, IBEND
  real(kind=wp), intent(inout) :: Array(mArray)
  integer(kind=iwp), intent(out) :: nArray

  call Cho_Vectors_IO(LUCDER,1,ITK,ITQ,JSYM,Array,mArray,nArray,IBSTA,IBEND)

end subroutine Put_Cholesky_VectorsD

#ifdef _MOLCAS_MPP_

!-----------------------------------------------------------------------

subroutine Gather_Cholesky_Vectors(ITK,ITQ,JSYM,Array,mArray,nArray,NVLOC,NVTOT)

  integer(kind=iwp), intent(in) :: ITK, ITQ, JSYM, mArray, NVLOC, NVTOT
  real(kind=wp), intent(inout) :: Array(mArray)
  integer(kind=iwp), intent(out) :: nArray
  integer(kind=iwp) :: ICASE, iOff, ISYK, iVecSTA, iVOff, LGLOB, LLOC, myRank, nProcs, NQK, NVCHUNK, NVCMAX, NVPart
  integer(kind=iwp), allocatable :: NVALL(:)
  real(kind=wp), allocatable :: LocBuf(:)

  ICASE = Cho_Case(ITK,ITQ)

  ! save the local blocks (LLOC ~ mArray/nProcs elements): the larger gathered blocks overwrite them
  LLOC = 0
  do ISYK=1,NSYM
    LLOC = LLOC+NPQ_CHOTYPE(ICASE,ISYK,JSYM)*NVLOC
  end do
  call mma_allocate(LocBuf,max(LLOC,1),Label='LocBuf')
  LocBuf(1:LLOC) = Array(1:LLOC)

  ! gather in chunks of consecutive vectors to stay under 2 GB
  myRank = GA_NodeID()
  nProcs = GA_NNodes()
  call mma_allocate(NVALL,[0,nProcs-1],Label='NVALL')
  NVALL(:) = 0
  NVALL(myRank) = NVLOC
  call GAIGOP(NVALL,nProcs,'+')
  iVOff = sum(NVALL(0:myRank-1))

  LLOC = 1
  LGLOB = 1
  do ISYK=1,NSYM
    NQK = NPQ_CHOTYPE(ICASE,ISYK,JSYM)
    if (NQK == 0) cycle
    NVCMAX = max(MAXRECV/NQK,1)
    do iVecSTA=0,NVTOT-1,NVCMAX
      NVCHUNK = min(NVCMAX,NVTOT-iVecSTA)
      iOff = min(max(iVecSTA-iVOff,0),NVLOC)
      NVPart = max(min(iVecSTA+NVCHUNK,iVOff+NVLOC)-max(iVecSTA,iVOff),0)
      call allgather(LocBuf(LLOC+NQK*iOff:),NQK*NVPart,Array(LGLOB+NQK*iVecSTA:),NQK*NVCHUNK)
    end do
    LLOC = LLOC+NQK*NVLOC ! address for the next symmetry
    LGLOB = LGLOB+NQK*NVTOT
  end do

  nArray = LGLOB-1 ! LGLOB started at 1

  call mma_deallocate(NVALL)
  call mma_deallocate(LocBuf)

end subroutine Gather_Cholesky_Vectors

!-----------------------------------------------------------------------

subroutine Scatter_Cholesky_Vectors(ITK,ITQ,JSYM,Array,mArray,Loc,mLoc,nLoc,NVLOC,NVTOT)

  integer(kind=iwp), intent(in) :: ITK, ITQ, JSYM, mArray, mLoc, NVLOC, NVTOT
  real(kind=wp), intent(in) :: Array(mArray)
  real(kind=wp), intent(inout) :: Loc(mLoc)
  integer(kind=iwp), intent(out) :: nLoc
  integer(kind=iwp) :: ICASE, iOff, iProc, ISYK, iVecSTA, iVOff, iVOffP, LGLOB, LLOC, myRank, nProcs, NQK, NVCHUNK, NVCMAX
  integer(kind=MPIInt) :: IERROR4
  integer(kind=iwp), allocatable :: NVALL(:)
  integer(kind=MPIInt), allocatable :: NRECV4(:)

  ICASE = Cho_Case(ITK,ITQ)

  myRank = GA_NodeID()
  nProcs = GA_NNodes()
  call mma_allocate(NVALL,[0,nProcs-1],Label='NVALL')
  call mma_allocate(NRECV4,[0,nProcs-1],Label='NRECV4')
  NVALL(:) = 0
  NVALL(myRank) = NVLOC
  call GAIGOP(NVALL,nProcs,'+')
  iVOff = sum(NVALL(0:myRank-1))

  ! reduce in chunks of consecutive vectors to stay under 2 GB
  LLOC = 1
  LGLOB = 1
  do ISYK=1,NSYM
    NQK = NPQ_CHOTYPE(ICASE,ISYK,JSYM)
    if (NQK == 0) cycle
    NVCMAX = max(MAXRECV/NQK,1)
    do iVecSTA=0,NVTOT-1,NVCMAX
      NVCHUNK = min(NVCMAX,NVTOT-iVecSTA)
      iVOffP = 0
      do iProc=0,nProcs-1
        NRECV4(iProc) = int(NQK*max(min(iVecSTA+NVCHUNK,iVOffP+NVALL(iProc))-max(iVecSTA,iVOffP),0),kind=MPIInt)
        iVOffP = iVOffP+NVALL(iProc)
      end do
      iOff = min(max(iVecSTA-iVOff,0),NVLOC)
      call MPI_Reduce_Scatter(Array(LGLOB+NQK*iVecSTA),Loc(min(LLOC+NQK*iOff,mLoc)),NRECV4,MPI_REAL8,MPI_SUM,MPI_COMM_WORLD, &
                              IERROR4)
      if (IERROR4 /= 0) then
        write(u6,'(1X,A,I4)') 'ERROR: Scatter_Cholesky_Vectors: MPI_Reduce_Scatter ',IERROR4
        call AbEnd()
      end if
    end do
    LLOC = LLOC+NQK*NVLOC
    LGLOB = LGLOB+NQK*NVTOT
  end do

  nLoc = LLOC-1

  call mma_deallocate(NVALL)
  call mma_deallocate(NRECV4)

end subroutine Scatter_Cholesky_Vectors

#endif

end module Cholesky_Vectors
