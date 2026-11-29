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
! Copyright (C) 2026, Yoshio Nishimoto                                 *
!***********************************************************************

#include "compiler_features.h"
#ifdef _MOLCAS_MPP_

subroutine DIADNS_MPP(ISYM,ICASE,lg_V1,lg_V2,DPT2,NDPT2,LIST,mList)

use caspt2_module, only: NINDEP, NISUP
use GA_Wrapper, only: DBL_MB, GA_Destroy, GA_NNodes, GA_NodeId
use MPI_Wrapper, only: MPI_AllToAllV, MPI_COMM_WORLD, MPI_REAL8
use stdalloc, only: mma_allocate, mma_deallocate
use Definitions, only: wp, iwp, MPIInt

implicit none
integer(kind=iwp), intent(in) :: ISYM, ICASE, lg_V1, lg_V2, NDPT2, mList, LIST(mList)
real(kind=wp), intent(inout) :: DPT2(NDPT2)
integer(kind=iwp) :: IH, IHI, IL, ILO, IRANK, JH, JHI, JL, JLO, lg_R, MV1, MV2, MyRank, NCOLS, NIN, NINLOC, NIS, nProcs
logical(kind=iwp) :: bStat
integer(kind=iwp), allocatable :: NCOLSP(:), NROWS(:)
real(kind=wp), allocatable, target :: AmpLoc1(:), AmpLoc2(:)
real(kind=wp), pointer, contiguous :: AmpLocB(:)

! Distributed form of DIADNS, which TRDNS2D calls in parallel runs.
! Every rank turns its column stripe of the amplitudes into a row stripe, and DIADNS contracts the rows and the columns of the rank.

MyRank = GA_NodeId()
nProcs = GA_NNodes()
NIN = NINDEP(ISYM,ICASE)
NIS = NISUP(ISYM,ICASE)

! The rows and the columns of every rank
! The rows are striped as a global array lg_R (NIN,1) and the columns as lg_V1.
call GA_Create_Striped('H',NIN,1,'ROW',lg_R)
call mma_allocate(NCOLSP,nProcs,Label='NCOLSP')
call mma_allocate(NROWS,nProcs,Label='NROWS')
do IRANK=1,nProcs
  NROWS(IRANK) = 0
  call GA_Distribution(lg_R,IRANK-1,IL,IH,JL,JH)
  if (IL /= 0) NROWS(IRANK) = IH-IL+1
  NCOLSP(IRANK) = 0
  call GA_Distribution(lg_V1,IRANK-1,IL,IH,JL,JH)
  if (IL /= 0) NCOLSP(IRANK) = JH-JL+1
end do
bStat = GA_Destroy(lg_R)

! Get the T amplitudes distributed over the column index
NINLOC = NROWS(MyRank+1)
NCOLS = NCOLSP(MyRank+1)
MV1 = 1
MV2 = 1
if (NCOLS > 0) then
  call RHS_ACCESS(NIN,NIS,lg_V1,ILO,IHI,JLO,JHI,MV1)
  MV2 = MV1
  if (lg_V2 /= lg_V1) call RHS_ACCESS(NIN,NIS,lg_V2,ILO,IHI,JLO,JHI,MV2)
end if

! Get the T amplitudes distributed over the row index
call mma_allocate(AmpLoc1,NINLOC*NIS,Label='AmpLoc1')
call Redist_Rows(DBL_MB(MV1),AmpLoc1)
AmpLocB => AmpLoc1
if (lg_V2 /= lg_V1) then
  call mma_allocate(AmpLoc2,NINLOC*NIS,Label='AmpLoc2')
  call Redist_Rows(DBL_MB(MV2),AmpLoc2)
  AmpLocB => AmpLoc2
end if
call mma_deallocate(NCOLSP)
call mma_deallocate(NROWS)

! Here is the actual calculation
call DIADNS(ISYM,ICASE,NINLOC,NCOLS,AmpLoc1,AmpLocB,DBL_MB(MV1),DBL_MB(MV2),DPT2,NDPT2,LIST,mList)

call mma_deallocate(AmpLoc1)
call mma_deallocate(AmpLoc2,safe='*')
if (NCOLS > 0) then
  call RHS_RELEASE(lg_V1,ILO,IHI,JLO,JHI)
  if (lg_V2 /= lg_V1) call RHS_RELEASE(lg_V2,ILO,IHI,JLO,JHI)
end if

contains

subroutine Redist_Rows(V,AmpLoc)

  use, intrinsic :: iso_c_binding, only: c_int
  use Definitions, only: RtoB

  real(kind=wp), intent(in) :: V(NIN,NCOLS)
  real(kind=wp), intent(out) :: AmpLoc(NINLOC,NIS)
  integer(kind=iwp) :: IROW, ISD, J, JOFF, JRANK, JSTA, NCOLMX, NW, NWR
  integer(kind=MPIInt) :: IERR
  integer(kind=MPIInt), allocatable :: RCOUNT(:), RDISP(:), SCOUNT(:), SDISP(:)
  real(kind=wp), allocatable :: SENDBUF(:)
  integer(kind=iwp), parameter :: MAXRECV = (huge(1_c_int)-mod(int(huge(1_c_int),kind=iwp),RtoB))/RtoB

  ! Redistribute the column stripe V of this rank (NIN,NCOLS) into the row stripe AmpLoc (NINLOC,NIS) with MPI_AllToAllV

  NCOLMX = max(1,MAXRECV/max(NIN,1))

  call mma_allocate(RCOUNT,nProcs,Label='RCOUNT')
  call mma_allocate(RDISP,nProcs,Label='RDISP')
  call mma_allocate(SCOUNT,nProcs,Label='SCOUNT')
  call mma_allocate(SDISP,nProcs,Label='SDISP')
  call mma_allocate(SENDBUF,max(1,NIN*min(NCOLMX,NCOLS)),Label='SENDBUF')

  do JOFF=0,maxval(NCOLSP)-1,NCOLMX
    NW = max(0,min(NCOLMX,NCOLS-JOFF))
    IROW = 1
    JSTA = 0
    do JRANK=1,nProcs
      ISD = (IROW-1)*NW
      SCOUNT(JRANK) = int(NROWS(JRANK)*NW,kind=MPIInt)
      SDISP(JRANK) = int(ISD,kind=MPIInt)
      do J=1,NW
        SENDBUF(ISD+(J-1)*NROWS(JRANK)+1:ISD+J*NROWS(JRANK)) = V(IROW:IROW+NROWS(JRANK)-1,JOFF+J)
      end do
      NWR = max(0,min(NCOLMX,NCOLSP(JRANK)-JOFF))
      RCOUNT(JRANK) = int(NINLOC*NWR,kind=MPIInt)
      RDISP(JRANK) = int(NINLOC*(JSTA+JOFF),kind=MPIInt)
      IROW = IROW+NROWS(JRANK)
      JSTA = JSTA+NCOLSP(JRANK)
    end do
    call MPI_AllToAllV(SENDBUF,SCOUNT,SDISP,MPI_REAL8,AmpLoc,RCOUNT,RDISP,MPI_REAL8,MPI_COMM_WORLD,IERR)
  end do

  call mma_deallocate(RCOUNT)
  call mma_deallocate(RDISP)
  call mma_deallocate(SCOUNT)
  call mma_deallocate(SDISP)
  call mma_deallocate(SENDBUF)

end subroutine Redist_Rows

end subroutine DIADNS_MPP

#elif ! defined (EMPTY_FILES)

! Some compilers do not like empty files
#include "macros.fh"
dummy_empty_procedure(DIADNS_MPP)

#endif
