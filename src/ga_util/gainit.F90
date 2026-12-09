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
! Copyright (C) 1995, Martin Schuetz                                   *
!               1998, Roland Lindh                                     *
!               2000-2015, Steven Vancoillie                           *
!***********************************************************************

! initialize GA, returns rank of process and # of processes
subroutine GAInit()
!***********************************************************************
!     purpose: initialize DGA and set the global rank and number of    *
!              processes in mpp_procid and mpp_nprocs. Then also set   *
!              the (initial) local myRank and nProcs variables.        *
!              Abort if the MPI library and the MPI module the code    *
!              was compiled with disagree on the size of MPI_INTEGER.  *
!***********************************************************************

use Para_Info, only: MyRank, nProcs
#ifdef _MOLCAS_MPP_
use Para_Info, only: mpp_nprocs, mpp_procid, mpp_workshare
use GA_Wrapper, only: GA_NNodes, GA_NodeId
use MPI_Wrapper, only: MPI_INTEGER, MPI_Type_Size
use Definitions, only: iwp, MPIInt
#endif

implicit none
#ifdef _MOLCAS_MPP_
integer(kind=iwp) :: iRC, molcas_nprocs
integer(kind=MPIInt) :: iRC2, nBytes
character(len=80) :: Msg
character(len=8) :: molcas_nprocs_env

! SVC: bypass MPI initialization if only 1 process, this is needed for a
! specific version of GEO (so that the serial tasks which are run by MPI
! do not try to re-initialize MPI). This has the consequence that for any
! calculation where the number of processes is 1, calls to MPI/GA will fail
! at runtime (even though it will compile when inside _MOLCAS_MPP_!)
call get_environment_variable('MOLCAS_NPROCS',molcas_nprocs_env)
if (molcas_nprocs_env(1:1) == ' ') then
  molcas_nprocs = -1
else
  read(molcas_nprocs_env,*) molcas_nprocs
end if
if (molcas_nprocs /= 1) then
# ifdef _GA_
  call mpi_init(iRC2)
  call ga_initialize()
  call ga_replace_ma()
# else
  call ga_initialize()
# endif
  ! The MPI library must use the integer size of the MPI module the code
  ! was compiled with, or every integer argument of an MPI call is
  ! truncated or padded. Example: Intel MPI with 64-bit integers needs its
  ! ILP64 library (libmpi_ilp64, "mpif90 -ilp64"); with the LP64 library
  ! the counts of MPI_AllToAll in MKSC_G3_MPP (CASPT2) came out as garbage.
  ! nBytes and iRC2 are zeroed first, so that a library writing 4 bytes
  ! into the 8-byte variables gives 4 and 0.
  nBytes = 0
  iRC2 = 0
  call MPI_Type_Size(MPI_INTEGER,nBytes,iRC2)
  if (iRC2 /= 0) call SysAbendMsg('GAInit','MPI_Type_Size(MPI_INTEGER) failed.',' ')
  if (nBytes /= storage_size(nBytes,kind=iwp)/8) then
    write(Msg,'(a,i0,a,i0,a)') 'MPI_INTEGER: ',nBytes,' bytes in the MPI library, ',storage_size(nBytes,kind=iwp)/8, &
                               ' in the MPI module.'
    call SysAbendMsg('GAInit',trim(Msg),' With Intel MPI and 64-bit integers, use its ILP64 library (libmpi_ilp64, mpif90 -ilp64).')
  end if
  mpp_procid = ga_nodeid()
  mpp_nprocs = ga_nnodes()
  mpp_workshare = .true.
  ! make each slave process go to its proper work directory
  call slaveschdir(mpp_procid,iRC)
  if (iRC /= 0) call Abend()
else
  mpp_procid = 0
  mpp_nprocs = 1
  mpp_workshare = .false.
end if
MyRank = mpp_procid
nProcs = mpp_nprocs
#else
MyRank = 0
nProcs = 1
#endif

end subroutine GAInit
