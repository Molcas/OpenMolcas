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

!***********************************************************************
! Module Cho_LK_Map: scatter of Cholesky vectors from reduced-set storage Lrs(rs,J) into the
! shell-pair blocked full storage L_Full (type L_Full_Type), with a precomputed map.
!
! It does what CHO_getShFull does, but the target address of every reduced-set element is
! computed once per reduced set (LK_Map_Build) instead of once per element and vector, and the
! scatter (LK_GetShFull) works one shell pair at a time over all vectors of the batch, so that
! the writes stay within the small blocks of that shell pair. Used by the LK exchange of SCF,
! CASSCF and MCLR.
!
! Map layout (type LK_Map_Type), for element jRab = 1..nR of the reduced set at iLoc:
!   mPos(k,jRab)  position in L_Full%A0 of the element for vector 1
!   mStr(k,jRab)  increment of that position per vector (the leading dimension of the block)
!                 k = 1: L(a,J,b); k = 2: L(b,J,a) (JSYM = 1 only; 0 otherwise)
!   mShp(jRab)    reduced shell-pair index iShp_rs(iShp) of the element
!   mRun(1:nRun+1) first element of each run of consecutive elements of one shell pair
!                 (mRun(nRun+1) = nR+1); ShpRuns = .true. if every shell pair is one run.
! The positions come from the block offsets L_Full%SPB(:,:,:)%iOff set by Allocate_L_Full,
! with the block layout A3(1:n1,1:JNUM,1:n2), so they are valid while L_Full is unchanged.
!***********************************************************************

module Cho_LK_Map

use Cholesky, only: iBasSh, iiBstR, IndRed, IndRSh, iRS2F, iShlSO, iSOShl, nDimRS, nnBstR
use Cholesky_Structures, only: L_Full_Type
use Symmetry_Info, only: Mul
#ifdef _OPENMP
use omp_lib, only: omp_get_thread_num
#endif
use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Zero
use Definitions, only: wp, iwp, u6

implicit none
private

! map from the reduced set at iLoc to L_Full; see the module header for the layout
type LK_Map_Type
  integer(kind=iwp) :: nR = 0                     ! number of elements of the reduced set
  integer(kind=iwp) :: jSym = 0                   ! symmetry of the vectors
  integer(kind=iwp) :: nRun = 0                   ! number of shell-pair runs
  logical(kind=iwp) :: ShpRuns = .false.          ! every shell pair is a single run
  integer(kind=iwp), allocatable :: mPos(:,:)     ! (2,nR) positions in L_Full%A0, vector 1
  integer(kind=iwp), allocatable :: mStr(:,:)     ! (2,nR) increments per vector
  integer(kind=iwp), allocatable :: mShp(:)       ! (nR) reduced shell-pair index
  integer(kind=iwp), allocatable :: mRun(:)       ! (nRun+1) first element of each run
end type LK_Map_Type

! integers of the map per reduced-set element: 2 (mPos) + 2 (mStr) + 1 (mShp), for the memory
! estimates of the callers (an integer word counted as a real word, as elsewhere in the backend)
integer(kind=iwp), parameter :: LK_Map_nInt_per_RS = 5

public :: LK_GetShFull, LK_Map_Build, LK_Map_Free, LK_Map_nInt_per_RS, LK_Map_Type

contains

!***********************************************************************
subroutine LK_Map_Build(Map,L_Full,jSym,iLoc,IREDC,iShp_rs,nnShl)
! Builds Map for the reduced set at location iLoc (reduced set IREDC, vectors of symmetry jSym)
! and the blocks of L_Full (allocated by Allocate_L_Full for this reduced set).
!   Map      (out)  the map
!   L_Full   (in)   target storage; only its block offsets and shapes are read
!   jSym, iLoc, IREDC (in)
!   iShp_rs  (in)   reduced shell-pair index of every shell pair (as for Allocate_L_Full)
!   nnShl    (in)   number of reduced shell pairs (range of iShp_rs)

  type(LK_Map_Type), intent(out) :: Map
  type(L_Full_Type), intent(in) :: L_Full
  integer(kind=iwp), intent(in) :: jSym, iLoc, IREDC, iShp_rs(:), nnShl
  integer(kind=iwp) :: i1, iag, ias, iaSg, iaSh, ibg, ibs, ibSg, ibSh, iRab, iRun, iShp, iSyma, iSymb, jRab, kRab, nR
  integer(kind=iwp), allocatable :: nSeen(:)
  integer(kind=iwp), external :: cho_isao

  nR = nnBstR(jSym,iLoc)
  if (nR /= nDimRS(jSym,IREDC)) then
    write(u6,*) 'LK_Map_Build: inconsistent reduced set dimensions ',nR,nDimRS(jSym,IREDC)
    call Abend()
  end if
  Map%nR = nR
  Map%jSym = jSym
  call mma_allocate(Map%mPos,2,max(nR,1),Label='mPos')
  call mma_allocate(Map%mStr,2,max(nR,1),Label='mStr')
  call mma_allocate(Map%mShp,max(nR,1),Label='mShp')

  do jRab=1,nR
    kRab = iiBstr(jSym,iLoc)+jRab
    iRab = IndRed(kRab,iLoc) ! addr in 1st red set
    iShp = IndRSh(iRab) ! shell pair to which it belongs
    iag = iRS2F(1,iRab) ! global address
    ibg = iRS2F(2,iRab)
    iaSh = iSOShl(iag) ! shell to which it belongs
    ibSh = iSOShl(ibg)
    iaSg = iShlSO(iag) ! index of SO within its shell
    ibSg = iShlSO(ibg)
    iSyma = cho_isao(iag) ! symmetry block
    iSymb = Mul(jSym,iSyma) ! iSyma >= iSymb
    ias = iaSg-iBasSh(iSyma,iaSh) ! addr within its shell
    ibs = ibSg-iBasSh(iSymb,ibSh)
    Map%mShp(jRab) = iShp_rs(iShp)
    if (jSym == 1) then
      ! L(a,J,b) and L(b,J,a)
      call SetPos(Map,L_Full,1,jRab,iSyma,iShp_rs(iShp),1,ias,ibs)
      i1 = 1
      if (ibSh /= iaSh) i1 = 2
      call SetPos(Map,L_Full,2,jRab,iSyma,iShp_rs(iShp),i1,ibs,ias)
    else
      i1 = 1
      if (iaSh < ibSh) i1 = 2
      call SetPos(Map,L_Full,1,jRab,iSyma,iShp_rs(iShp),i1,ias,ibs)
      Map%mPos(2,jRab) = 0
      Map%mStr(2,jRab) = 0
    end if
  end do

  ! runs of consecutive elements of the same shell pair (the reduced sets are ordered by shell
  ! pairs); LK_GetShFull works run by run if every shell pair is a single run
  Map%nRun = 0
  do jRab=1,nR
    if (jRab == 1) then
      Map%nRun = 1
    else if (Map%mShp(jRab) /= Map%mShp(jRab-1)) then
      Map%nRun = Map%nRun+1
    end if
  end do
  call mma_allocate(Map%mRun,Map%nRun+1,Label='mRun')
  call mma_allocate(nSeen,nnShl,Label='nSeen')
  nSeen(:) = 0
  iRun = 0
  do jRab=1,nR
    if (jRab > 1) then
      if (Map%mShp(jRab) == Map%mShp(jRab-1)) cycle
    end if
    iRun = iRun+1
    Map%mRun(iRun) = jRab
    nSeen(Map%mShp(jRab)) = nSeen(Map%mShp(jRab))+1
  end do
  Map%mRun(Map%nRun+1) = nR+1
  Map%ShpRuns = all(nSeen(:) <= 1)
  call mma_deallocate(nSeen)

end subroutine LK_Map_Build

!***********************************************************************
subroutine SetPos(Map,L_Full,k,jRab,iSyma,iShpR,iBlk,i,j)
! Map entry k of element jRab: position in L_Full%A0 of A3(i,1,j) of the block
! (iSyma,iShpR,iBlk) of L_Full, from the block offset iOff and the block shape A3(n1,JNUM,n2),
! and the increment n1 per vector.
!   Map     (inout)  mPos(k,jRab) and mStr(k,jRab) are set
!   L_Full  (in)     only the block offsets and shapes are read
!   k, jRab, iSyma, iShpR, iBlk, i, j (in)

  type(LK_Map_Type), intent(inout) :: Map
  type(L_Full_Type), intent(in) :: L_Full
  integer(kind=iwp), intent(in) :: k, jRab, iSyma, iShpR, iBlk, i, j
  integer(kind=iwp) :: n1, nJ

  n1 = size(L_Full%SPB(iSyma,iShpR,iBlk)%A3,1,kind=iwp)
  nJ = size(L_Full%SPB(iSyma,iShpR,iBlk)%A3,2,kind=iwp)
  Map%mPos(k,jRab) = L_Full%SPB(iSyma,iShpR,iBlk)%iOff+(i-1)+n1*nJ*(j-1)
  Map%mStr(k,jRab) = n1

end subroutine SetPos

!***********************************************************************
subroutine LK_Map_Free(Map)
! Frees the arrays of Map.

  type(LK_Map_Type), intent(inout) :: Map

  call mma_deallocate(Map%mPos)
  call mma_deallocate(Map%mStr)
  call mma_deallocate(Map%mShp)
  call mma_deallocate(Map%mRun)
  Map%nR = 0
  Map%nRun = 0
  Map%ShpRuns = .false.

end subroutine LK_Map_Free

!***********************************************************************
subroutine LK_GetShFull(Map,Lrs,JNUM,L_Full,SvShp,nThr)
! Lrs(rs,J) --> L_Full (shell-pair blocked full storage), and SvShp(iShp,1) = max over the
! vectors J of the squared norm of shell pair iShp, sum_{rs in iShp} Lrs(rs,J)**2.
!   Map     (in)     map of the reduced set (LK_Map_Build)
!   Lrs     (in)     vectors in reduced-set storage, Lrs(1:Map%nR,1:JNUM)
!   JNUM    (in)     number of vectors in the batch (as in the allocation of L_Full)
!   L_Full  (inout)  only the elements of the reduced set are written; the others stay zero
!                    from the allocation (precondition: L_Full freshly allocated for this
!                    reduced set and JNUM, or only ever written by LK_GetShFull)
!   SvShp   (out)    (nnShl,2); column 1 as above, column 2 zero
!   nThr    (in)     number of threads (1: no parallel region)
! Results are the same as those of CHO_getShFull, bit for bit (same summation order per shell
! pair).

  type(LK_Map_Type), intent(in) :: Map
  real(kind=wp), intent(in) :: Lrs(:,:)
  integer(kind=iwp), intent(in) :: JNUM, nThr
  type(L_Full_Type), intent(inout) :: L_Full
  real(kind=wp), intent(out) :: SvShp(:,:)
  integer(kind=iwp) :: iRun, iThr, jRab, JVEC, nnShl
  real(kind=wp) :: s, sMax, v
  real(kind=wp), allocatable :: SvM(:,:), SvT(:,:)

  if ((size(Lrs,1,kind=iwp) < Map%nR) .or. (size(Lrs,2,kind=iwp) < JNUM)) then
    write(u6,*) 'LK_GetShFull: Lrs is ',size(Lrs,1,kind=iwp),' x ',size(Lrs,2,kind=iwp),', needs ',Map%nR,' x ',JNUM
    call Abend()
  end if
  nnShl = size(SvShp,1,kind=iwp)
  SvShp(:,:) = Zero

  if (Map%ShpRuns) then
    ! One shell pair (run) at a time, all vectors. Thread safe: run iRun writes only the
    ! elements of L_Full of its own shell pair and only SvShp(mShp(run),1); every shell pair is a
    ! single run (ShpRuns), so no two runs write the same element.
!$omp parallel do default(none) shared(JNUM,L_Full,Lrs,Map,SvShp) private(iRun,jRab,JVEC,s,sMax,v) &
!$omp schedule(dynamic,16) if(nThr > 1)
    do iRun=1,Map%nRun
      sMax = Zero
      do JVEC=1,JNUM
        s = Zero
        if (Map%jSym == 1) then
          do jRab=Map%mRun(iRun),Map%mRun(iRun+1)-1
            v = Lrs(jRab,JVEC)
            L_Full%A0(Map%mPos(1,jRab)+Map%mStr(1,jRab)*(JVEC-1)) = v
            L_Full%A0(Map%mPos(2,jRab)+Map%mStr(2,jRab)*(JVEC-1)) = v
            s = s+v**2
          end do
        else
          do jRab=Map%mRun(iRun),Map%mRun(iRun+1)-1
            v = Lrs(jRab,JVEC)
            L_Full%A0(Map%mPos(1,jRab)+Map%mStr(1,jRab)*(JVEC-1)) = v
            s = s+v**2
          end do
        end if
        sMax = max(sMax,s)
      end do
      SvShp(Map%mShp(Map%mRun(iRun)),1) = sMax
    end do
!$omp end parallel do
    return
  end if

  ! General case (a shell pair split over several runs): threads over vectors. Thread safe:
  ! vector JVEC writes only its own elements of L_Full; the shell-pair norms are accumulated
  ! per thread (SvT, SvM) and combined in a critical section. SvM and SvT are per-thread
  ! scratch (column iThr), allocated before the parallel region (mma_allocate is not thread safe).
  call mma_allocate(SvM,[1,nnShl],[0,nThr-1],Label='SvM')
  call mma_allocate(SvT,[1,nnShl],[0,nThr-1],Label='SvT')
!$omp parallel default(none) shared(JNUM,L_Full,Lrs,Map,nnShl,SvM,SvShp,SvT) private(iThr,jRab,JVEC,v) if(nThr > 1)
  iThr = 0
# ifdef _OPENMP
  iThr = omp_get_thread_num()
# endif
  SvM(:,iThr) = Zero
!$omp do schedule(static)
  do JVEC=1,JNUM
    SvT(:,iThr) = Zero
    if (Map%jSym == 1) then
      do jRab=1,Map%nR
        v = Lrs(jRab,JVEC)
        L_Full%A0(Map%mPos(1,jRab)+Map%mStr(1,jRab)*(JVEC-1)) = v
        L_Full%A0(Map%mPos(2,jRab)+Map%mStr(2,jRab)*(JVEC-1)) = v
        SvT(Map%mShp(jRab),iThr) = SvT(Map%mShp(jRab),iThr)+v**2
      end do
    else
      do jRab=1,Map%nR
        v = Lrs(jRab,JVEC)
        L_Full%A0(Map%mPos(1,jRab)+Map%mStr(1,jRab)*(JVEC-1)) = v
        SvT(Map%mShp(jRab),iThr) = SvT(Map%mShp(jRab),iThr)+v**2
      end do
    end if
    SvM(:,iThr) = max(SvM(:,iThr),SvT(:,iThr))
  end do
!$omp end do
!$omp critical (LK_GetShFull_SvShp)
  SvShp(:,1) = max(SvShp(:,1),SvM(:,iThr))
!$omp end critical (LK_GetShFull_SvShp)
!$omp end parallel
  call mma_deallocate(SvM)
  call mma_deallocate(SvT)

end subroutine LK_GetShFull

end module Cho_LK_Map
