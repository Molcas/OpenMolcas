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

subroutine OLagNS_RI_Striped(iSym0,NBSQT,MaxVec_PT2,DPT2C,DPT2Canti,A_PT2)

use ADDRHS_STRIPED, only: RHSLOC_SIZES
use Symmetry_Info, only: Mul
use ChoCASPT2, only: NumCho_PT2
use CHOVEC_IO, only: NPQ_CHOTYPE, NVGLB_CHOBATCH, NVLOC_CHOBATCH, NVTOT_CHOSYM
use Cholesky_Vectors, only: Gather_Cholesky_Vectors, Get_Cholesky_Vectors, Get_Cholesky_VectorsD, Put_Cholesky_VectorsD, &
                            Scatter_Cholesky_Vectors
use PrintLevel, only: DEBUG, USUAL, VERBOSE
use EQSOLV, only: HOnDisk, iCaseH1, iCaseH2, IVECC2
use GA_Wrapper, only: DBL_MB, GA_NNodes, GA_NodeId
use caspt2_global, only: do_csf, iPrGlb, LURHS
use CI_Lib_Info, only: CI_Lib_Space
use Orbital_Spaces, only: NASH
use SUPERINDEX, only: KAGEB, KAGTB, KIGEJ, KIGTJ, KTGEU, KTGTU, KTU, KTUV
use caspt2_module, only: HZERO, IOFFRHS, NAES, NAGEB, NAGEBES, NAGTB, NAGTBES, NASHT, NASUP, NBTCH, NBTCHES, NFRO, NIES, NIGEJ, &
                         NIGEJES, NIGTJ, NIGTJES, NINDEP, NISH, NISUP, NSES, NSSH, NSYM, NTGEU, NTGEUES, NTGTU, NTGTUES, NTU, &
                         NTUES, NTUV, NTUVES
use SC_NEVPT2, only: SC_NEVPT2_NINDEP, SC_Prop
use BLAS_wrappers, only: dcopy_, dgemm_
use stdalloc, only: mma_allocate, mma_deallocate, mma_MaxDBLE
use Constants, only: Zero, One, Two, Three, Half, Quart, OneHalf
use Definitions, only: wp, iwp, u6

implicit none
integer(kind=iwp), intent(in) :: iSym0, NBSQT, MaxVec_PT2
real(kind=wp), intent(inout) :: DPT2C(NBSQT), DPT2Canti(NBSQT), A_PT2(MaxVec_PT2,MaxVec_PT2)
integer(kind=iwp) :: IB, IB1, IB2, IBEND, IBGRP, IBSTA, iOffVec, iRank, ISYK, iT, JBGRP, JSYM, MINNICE_J(8), MINSLOW, MINSLOWMX, &
                     MXAVAIL, MXBATCH_J(8), MXBGRP, MXCHOVEC, MXVLOC, MyRank, NALL, NBGRP, nCho, nChoT(4), NCHOVEC, nFixed, NGRP, &
                     NLOC, NPIGAT, NPIPER, NPIT(4,8), nProcs, nSh(8,3), NSTR, NSYM1, NV, NVBATCH, NVGRP, NVLOC, NVLOCMX, NWRK, &
                     NWRKMIN, NWRKTGT
real(kind=wp) :: SCLNEL
integer(kind=iwp), allocatable :: BGRP(:,:), iRankBase(:), IVOFF(:,:), nCumLoc(:), NVRank(:,:), NVRank_J(:,:)
real(kind=wp), allocatable :: ChoAA(:), ChoAV(:), ChoDAA(:), ChoDAV(:), ChoDIA(:), ChoDIV(:), ChoDLoc(:), ChoIA(:), ChoIV(:), &
                              DPT2C_(:), DPT2Canti_(:)
real(kind=wp), allocatable, target :: WRK(:)
integer(kind=iwp), parameter :: Inactive = 1, Active = 2, Virtual = 3, ITYK(4) = [Inactive,Active,Active,Inactive], &
                                ITYQ(4) = [Active,Active,Virtual,Virtual], tAA = 2, tAV = 3, tIA = 1, tIV = 4
real(kind=wp), parameter :: SQ2 = sqrt(Two), SQ3 = sqrt(Three), SQ32 = sqrt(OneHalf), SQH = sqrt(Half)

! Striped version of OLagNS_RI, selected with PRHS = 4 or STRIPED (iParRHS = 4).
!
! OLagNS_RI replicates the amplitudes and contracts them with the local Cholesky vectors.
! Here, the Cholesky vectors are gathered instead, and each process contracts only the amplitude columns of its own stripe.

nSh(1:nSym,Inactive) = NISH(1:nSym)
nSh(1:nSym,Active) = NASH(1:nSym)
nSh(1:nSym,Virtual) = NSSH(1:nSym)

MyRank = GA_NodeID()
nProcs = GA_NNodes()

if (IPRGLB >= VERBOSE) write(u6,'(1X,A)') ' Using OLagNS_RI (STRIPED) algorithm'
SCLNEL = One/real(max(1,CI_Lib_Space(1)%nActEl),kind=wp)
!                                                                      *
!***********************************************************************
!                                                                      *

call RHSLOC_SIZES(NALL,NGRP,NSYM1)
call GAIGOP_SCAL(NSYM1,'max')
NSTR = NSYM1
if (do_csf) NSTR = 2*NSYM1
nFixed = NSTR+NBSQT
if (do_csf) nFixed = nFixed+NBSQT
NWRKMIN = max(NASHT**3,maxval(NSSH(1:NSYM))**2,maxval(NSSH(1:NSYM))*NASHT)
NWRKTGT = max(NWRKMIN,2**24)

! NVRank_J(r,JSYM): the vectors of the process r in JSYM
call mma_allocate(NVRank_J,[0,nProcs-1],[1,NSYM],Label='NVRank_J')
NVRank_J(:,:) = 0
NVRank_J(MyRank,1:NSYM) = NumCho_PT2(1:NSYM)
call GAIGOP(NVRank_J,nProcs*NSYM,'+')

MXBATCH_J(:) = 0
NPIT(:,:) = 0
MINNICE_J(:) = 0
MINSLOWMX = 0
do JSYM=1,NSYM
  IB1 = NBTCHES(JSYM)+1
  IB2 = NBTCHES(JSYM)+NBTCH(JSYM)
  if (IB2 < IB1) cycle
  do ISYK=1,NSYM
    do iT=1,4
      NPIT(iT,JSYM) = NPIT(iT,JSYM)+NPQ_CHOTYPE(iT,ISYK,JSYM)
    end do
  end do
  MXVLOC = maxval(NVRank_J(:,JSYM))
  MXBATCH_J(JSYM) = maxval(NVGLB_CHOBATCH(IB1:IB2))
  ! per vector: gathered Cho and ChoD of the four types, and the largest slice of ChoD received
  NPIGAT = maxval(NPIT(:,JSYM))
  NPIPER = sum(NPIT(:,JSYM))
  MINNICE_J(JSYM) = nFixed+NWRKTGT+2*NPIPER*NVTOT_CHOSYM(JSYM)+2*NPIGAT*MXVLOC
  MINSLOW = min(nFixed+NWRKMIN+2*NPIPER*MXBATCH_J(JSYM)+2*NPIGAT*min(MXVLOC,MXBATCH_J(JSYM)),MINNICE_J(JSYM))
  MINSLOWMX = max(MINSLOWMX,MINSLOW)
end do
call mma_MaxDBLE(MXAVAIL)
call GAIGOP_SCAL(MXAVAIL,'min')

if (MXAVAIL < MINSLOWMX) then
  ! the replicated algorithm needs no gathered vectors
  if (IPRGLB >= USUAL) then
    write(u6,*)
    write(u6,'(1X,A)') ' Not enough memory for the striped OLagNS_RI. The replicated algorithm is used instead'
    write(u6,*)
  end if
  call mma_deallocate(NVRank_J)
  call OLagNS_RI(iSym0,NBSQT,MaxVec_PT2,DPT2C,DPT2Canti,A_PT2)
  return
end if

if (SC_Prop) call SC_NEVPT2_NINDEP(1)

call mma_allocate(DPT2C_,NBSQT,Label='DPT2C_')
DPT2C_(:) = Zero
if (do_csf) then
  call mma_allocate(DPT2Canti_,NBSQT,Label='DPT2Canti_')
  DPT2Canti_(:) = Zero
else
  call mma_allocate(DPT2Canti_,1,Label='DPT2Canti_')
end if
call mma_allocate(iRankBase,[0,nProcs-1],Label='iRankBase')
call mma_allocate(nCumLoc,[0,nProcs-1],Label='nCumLoc')
iRankBase(0) = 0
do iRank=1,nProcs-1
  iRankBase(iRank) = iRankBase(iRank-1)+sum(NVRank_J(iRank-1,:))
end do
nCumLoc(:) = 0
call mma_deallocate(NVRank_J)
!                                                                      *
!***********************************************************************
!                                                                      *
do JSYM=1,NSYM

  IB1 = NBTCHES(JSYM)+1
  IB2 = NBTCHES(JSYM)+NBTCH(JSYM)
  MXBGRP = IB2-IB1+1
  if (MXBGRP <= 0) cycle

  NPIGAT = maxval(NPIT(:,JSYM))
  NPIPER = sum(NPIT(:,JSYM))

  ! Cut the batches into groups of at most MXCHOVEC vectors, but never fewer than the largest batch
  call mma_allocate(BGRP,2,MXBGRP,Label='BGRP')
  if (MXAVAIL >= MINNICE_J(JSYM)) then
    NBGRP = 1
    BGRP(1,1) = IB1
    BGRP(2,1) = IB2
  else
    MXCHOVEC = max((MXAVAIL-nFixed-NWRKMIN)/max(2*NPIPER+2*NPIGAT,1),MXBATCH_J(JSYM))
    NCHOVEC = 0
    NBGRP = 1
    BGRP(1,1) = IB1
    do IB=IB1,IB2
      NVBATCH = NVGLB_CHOBATCH(IB)
      NCHOVEC = NCHOVEC+NVBATCH
      if (NCHOVEC > MXCHOVEC) then
        BGRP(2,NBGRP) = IB-1
        NBGRP = NBGRP+1
        BGRP(1,NBGRP) = IB
        NCHOVEC = NVBATCH
      end if
    end do
    BGRP(2,NBGRP) = IB2
  end if

  ! vector counts of every process in every group, and the position of each in A_PT2 (processes first)
  call mma_allocate(NVRank,[0,nProcs-1],[1,NBGRP],Label='NVRank')
  call mma_allocate(IVOFF,[0,nProcs-1],[1,NBGRP],Label='IVOFF')
  NVRank(:,:) = 0
  NVGRP = 0
  NVLOCMX = 0
  do IBGRP=1,NBGRP
    NVRank(MyRank,IBGRP) = sum(NVLOC_CHOBATCH(BGRP(1,IBGRP):BGRP(2,IBGRP)))
  end do
  call GAIGOP(NVRank,nProcs*NBGRP,'+')
  do IBGRP=1,NBGRP
    NVGRP = max(NVGRP,sum(NVRank(:,IBGRP)))
    NVLOCMX = max(NVLOCMX,NVRank(MyRank,IBGRP))
  end do
  do iRank=0,nProcs-1
    IVOFF(iRank,1) = iRankBase(iRank)+nCumLoc(iRank)
    do IBGRP=2,NBGRP
      IVOFF(iRank,IBGRP) = IVOFF(iRank,IBGRP-1)+NVRank(iRank,IBGRP-1)
    end do
    nCumLoc(iRank) = nCumLoc(iRank)+sum(NVRank(iRank,:))
  end do

  call mma_allocate(ChoIA,max(NPIT(tIA,JSYM)*NVGRP,1),Label='ChoIA')
  call mma_allocate(ChoAA,max(NPIT(tAA,JSYM)*NVGRP,1),Label='ChoAA')
  call mma_allocate(ChoAV,max(NPIT(tAV,JSYM)*NVGRP,1),Label='ChoAV')
  call mma_allocate(ChoIV,max(NPIT(tIV,JSYM)*NVGRP,1),Label='ChoIV')
  call mma_allocate(ChoDIA,size(ChoIA,kind=iwp),Label='ChoDIA')
  call mma_allocate(ChoDAA,size(ChoAA,kind=iwp),Label='ChoDAA')
  call mma_allocate(ChoDAV,size(ChoAV,kind=iwp),Label='ChoDAV')
  call mma_allocate(ChoDIV,size(ChoIV,kind=iwp),Label='ChoDIV')
  NLOC = max(NPIGAT*NVLOCMX,1)
  call mma_allocate(ChoDLoc,NLOC,Label='ChoDLoc')
  call mma_MaxDBLE(NWRK)
  ! NLOC more is left for LocBuf in Gather_Cholesky_Vectors
  NWRK = max(min(NWRKTGT,NWRK-NSTR-NLOC),NWRKMIN)
  call mma_allocate(WRK,NWRK,Label='WRK')

  ! Loop over groups of batches of Cholesky vectors

  do IBGRP=1,NBGRP

    IBSTA = BGRP(1,IBGRP)
    IBEND = BGRP(2,IBGRP)
    NVLOC = NVRank(MyRank,IBGRP)
    NV = sum(NVRank(:,IBGRP))
    iOffVec = sum(NVRank(0:MyRank-1,IBGRP))
    nChoT(:) = NPIT(:,JSYM)*NV
    !                                                                  *
    !*******************************************************************
    !                                                                  *
    ! Gather Cho of the four types once
    call Get_Cholesky_Vectors(Inactive,Active,JSYM,ChoIA,size(ChoIA,kind=iwp),nCho,IBSTA,IBEND)
    call Gather_Cholesky_Vectors(Inactive,Active,JSYM,ChoIA,size(ChoIA,kind=iwp),nCho,NVLOC,NV)
    call Get_Cholesky_Vectors(Active,Active,JSYM,ChoAA,size(ChoAA,kind=iwp),nCho,IBSTA,IBEND)
    call Gather_Cholesky_Vectors(Active,Active,JSYM,ChoAA,size(ChoAA,kind=iwp),nCho,NVLOC,NV)
    call Get_Cholesky_Vectors(Active,Virtual,JSYM,ChoAV,size(ChoAV,kind=iwp),nCho,IBSTA,IBEND)
    call Gather_Cholesky_Vectors(Active,Virtual,JSYM,ChoAV,size(ChoAV,kind=iwp),nCho,NVLOC,NV)
    call Get_Cholesky_Vectors(Inactive,Virtual,JSYM,ChoIV,size(ChoIV,kind=iwp),nCho,IBSTA,IBEND)
    call Gather_Cholesky_Vectors(Inactive,Virtual,JSYM,ChoIV,size(ChoIV,kind=iwp),nCho,NVLOC,NV)
    ChoDIA(1:nChoT(tIA)) = Zero
    ChoDAA(1:nChoT(tAA)) = Zero
    ChoDAV(1:nChoT(tAV)) = Zero
    ChoDIV(1:nChoT(tIV)) = Zero

    if ((HZERO == 'DYALL') .and. (NVLOC > 0)) &
      call OLagNS_RI2(Active,Active,Active,Active,'N ',nChoT(tAA),nChoT(tAA),ChoAA,ChoAA,ChoDAA,ChoDAA,iOffVec,NVLOC)
    call OLagNS_RI2(Inactive,Active,Active,Active,'A ',nChoT(tIA),nChoT(tAA),ChoIA,ChoAA,ChoDIA,ChoDAA,0,NV)
    call OLagNS_RI2(Inactive,Active,Inactive,Active,'B ',nChoT(tIA),nChoT(tIA),ChoIA,ChoIA,ChoDIA,ChoDIA,0,NV)
    call OLagNS_RI2(Inactive,Virtual,Inactive,Active,'E ',nChoT(tIV),nChoT(tIA),ChoIV,ChoIA,ChoDIV,ChoDIA,0,NV)
    call OLagNS_RI2(Inactive,Virtual,Inactive,Virtual,'H ',nChoT(tIV),nChoT(tIV),ChoIV,ChoIV,ChoDIV,ChoDIV,0,NV)
    call OLagNS_RI2(Inactive,Virtual,Active,Active,'D1',nChoT(tIV),nChoT(tAA),ChoIV,ChoAA,ChoDIV,ChoDAA,0,NV)
    call OLagNS_RI2(Active,Virtual,Inactive,Virtual,'G ',nChoT(tAV),nChoT(tIV),ChoAV,ChoIV,ChoDAV,ChoDIV,0,NV)

    ! We have finished the IV contributions
    call Scatter_Cholesky_Vectors(Inactive,Virtual,JSYM,ChoDIV,size(ChoDIV,kind=iwp),ChoDLoc,size(ChoDLoc,kind=iwp),nCho,NVLOC,NV)
    call Put_Cholesky_VectorsD(Inactive,Virtual,JSYM,ChoDLoc,size(ChoDLoc,kind=iwp),nCho,IBSTA,IBEND)
    if (NVLOC > 0) call Cnst_A_PT2(tIV,ChoIV,IBGRP,IBGRP)

    call OLagNS_RI2(Active,Virtual,Active,Virtual,'F ',nChoT(tAV),nChoT(tAV),ChoAV,ChoAV,ChoDAV,ChoDAV,0,NV)
    call OLagNS_RI2(Active,Virtual,Active,Active,'C ',nChoT(tAV),nChoT(tAA),ChoAV,ChoAA,ChoDAV,ChoDAA,0,NV)

    ! We have finished the AA contributions
    call Scatter_Cholesky_Vectors(Active,Active,JSYM,ChoDAA,size(ChoDAA,kind=iwp),ChoDLoc,size(ChoDLoc,kind=iwp),nCho,NVLOC,NV)
    call Put_Cholesky_VectorsD(Active,Active,JSYM,ChoDLoc,size(ChoDLoc,kind=iwp),nCho,IBSTA,IBEND)
    if (NVLOC > 0) call Cnst_A_PT2(tAA,ChoAA,IBGRP,IBGRP)

    call OLagNS_RI2(Active,Virtual,Inactive,Active,'D2',nChoT(tAV),nChoT(tIA),ChoAV,ChoIA,ChoDAV,ChoDIA,0,NV)

    ! We have finished the AV contributions
    call Scatter_Cholesky_Vectors(Active,Virtual,JSYM,ChoDAV,size(ChoDAV,kind=iwp),ChoDLoc,size(ChoDLoc,kind=iwp),nCho,NVLOC,NV)
    call Put_Cholesky_VectorsD(Active,Virtual,JSYM,ChoDLoc,size(ChoDLoc,kind=iwp),nCho,IBSTA,IBEND)
    if (NVLOC > 0) call Cnst_A_PT2(tAV,ChoAV,IBGRP,IBGRP)

    ! We have finished the IA contributions
    call Scatter_Cholesky_Vectors(Inactive,Active,JSYM,ChoDIA,size(ChoDIA,kind=iwp),ChoDLoc,size(ChoDLoc,kind=iwp),nCho,NVLOC,NV)
    call Put_Cholesky_VectorsD(Inactive,Active,JSYM,ChoDLoc,size(ChoDLoc,kind=iwp),nCho,IBSTA,IBEND)
    if (NVLOC > 0) call Cnst_A_PT2(tIA,ChoIA,IBGRP,IBGRP)

  end do
  ! The terms between different groups: ChoD of the group JBGRP with Cho of the group IBGRP
  if (NBGRP > 1) then
    do IBGRP=1,NBGRP
      IBSTA = BGRP(1,IBGRP)
      IBEND = BGRP(2,IBGRP)
      NVLOC = NVRank(MyRank,IBGRP)
      NV = sum(NVRank(:,IBGRP))
      call Get_Cholesky_Vectors(Inactive,Active,JSYM,ChoIA,size(ChoIA,kind=iwp),nCho,IBSTA,IBEND)
      call Gather_Cholesky_Vectors(Inactive,Active,JSYM,ChoIA,size(ChoIA,kind=iwp),nCho,NVLOC,NV)
      call Get_Cholesky_Vectors(Active,Active,JSYM,ChoAA,size(ChoAA,kind=iwp),nCho,IBSTA,IBEND)
      call Gather_Cholesky_Vectors(Active,Active,JSYM,ChoAA,size(ChoAA,kind=iwp),nCho,NVLOC,NV)
      call Get_Cholesky_Vectors(Active,Virtual,JSYM,ChoAV,size(ChoAV,kind=iwp),nCho,IBSTA,IBEND)
      call Gather_Cholesky_Vectors(Active,Virtual,JSYM,ChoAV,size(ChoAV,kind=iwp),nCho,NVLOC,NV)
      call Get_Cholesky_Vectors(Inactive,Virtual,JSYM,ChoIV,size(ChoIV,kind=iwp),nCho,IBSTA,IBEND)
      call Gather_Cholesky_Vectors(Inactive,Virtual,JSYM,ChoIV,size(ChoIV,kind=iwp),nCho,NVLOC,NV)
      do JBGRP=1,NBGRP
        if ((JBGRP == IBGRP) .or. (NVRank(MyRank,JBGRP) == 0)) cycle
        call Cnst_A_PT2(tIA,ChoIA,JBGRP,IBGRP)
        call Cnst_A_PT2(tAA,ChoAA,JBGRP,IBGRP)
        call Cnst_A_PT2(tAV,ChoAV,JBGRP,IBGRP)
        call Cnst_A_PT2(tIV,ChoIV,JBGRP,IBGRP)
      end do
    end do
  end if
  !                                                                    *
  !*********************************************************************
  !                                                                    *
  call mma_deallocate(WRK)
  call mma_deallocate(ChoDLoc)
  call mma_deallocate(ChoIA)
  call mma_deallocate(ChoAA)
  call mma_deallocate(ChoAV)
  call mma_deallocate(ChoIV)
  call mma_deallocate(ChoDIA)
  call mma_deallocate(ChoDAA)
  call mma_deallocate(ChoDAV)
  call mma_deallocate(ChoDIV)
  call mma_deallocate(NVRank)
  call mma_deallocate(IVOFF)
  call mma_deallocate(BGRP)
end do
call mma_deallocate(iRankBase)
call mma_deallocate(nCumLoc)
!                                                                      *
!***********************************************************************
!                                                                      *
A_PT2(:,:) = Two*A_PT2(:,:)
call GADGOP(A_PT2,MaxVec_PT2**2,'+')

! Each process added the terms of its own amplitude columns
call GADGOP(DPT2C_,NBSQT,'+')
DPT2C(1:NBSQT) = DPT2C(1:NBSQT)+DPT2C_(1:NBSQT)
if (do_csf) then
  call GADGOP(DPT2Canti_,NBSQT,'+')
  DPT2Canti(1:NBSQT) = DPT2Canti(1:NBSQT)+DPT2Canti_(1:NBSQT)
end if
call mma_deallocate(DPT2C_)
call mma_deallocate(DPT2Canti_)

DPT2C(1:NBSQT) = DPT2C(1:NBSQT)*SCLNEL
if (do_csf) DPT2Canti(1:NBSQT) = DPT2Canti(1:NBSQT)*SCLNEL
if (SC_Prop) call SC_NEVPT2_NINDEP(2)

contains

!-----------------------------------------------------------------------

subroutine Cnst_A_PT2(iType,ChoT,iGrpD,iGrpL)

  integer(kind=iwp), intent(in) :: iType, iGrpD, iGrpL
  real(kind=wp), intent(in) :: ChoT(NPIT(iType,JSYM)*sum(NVRank(:,iGrpL)))
  integer(kind=iwp) :: iDum, iOffRank, iRank, ISYK, LG, LL, NQK, NVL, NVR, NVT

  ! A_PT2(I,J) = ChoD(I)*Cho(J)

  if (iGrpD /= iGrpL) &
    call Get_Cholesky_VectorsD(ITYK(iType),ITYQ(iType),JSYM,ChoDLoc,size(ChoDLoc,kind=iwp),iDum,BGRP(1,iGrpD),BGRP(2,iGrpD))
  NVL = NVRank(MyRank,iGrpD)
  NVT = sum(NVRank(:,iGrpL))
  LG = 1
  LL = 1
  do ISYK=1,NSYM
    NQK = NPQ_CHOTYPE(iType,ISYK,JSYM)
    if (NQK == 0) cycle
    do iRank=0,nProcs-1
      NVR = NVRank(iRank,iGrpL)
      if (NVR == 0) cycle
      iOffRank = sum(NVRank(0:iRank-1,iGrpL))
      call DGEMM_('T','N',NVL,NVR,NQK,One,ChoDLoc(LL),NQK,ChoT(LG+NQK*iOffRank),NQK, &
                  One,A_PT2(IVOFF(MyRank,iGrpD)+1,IVOFF(iRank,iGrpL)+1),MaxVec_PT2)
    end do
    LG = LG+NQK*NVT
    LL = LL+NQK*NVL
  end do

end subroutine Cnst_A_PT2

!-----------------------------------------------------------------------

subroutine Get_Stripe(iCase,iSym,iVec,T_Stripe,JLO,JHI)

  use Schur_Solver, only: Schur_H_Handle

  integer(kind=iwp), intent(in) :: iCase, iSym, iVec
  real(kind=wp), allocatable, intent(inout) :: T_Stripe(:,:)
  integer(kind=iwp), intent(out) :: JLO, JHI
  integer(kind=iwp) :: IDISK, IHI, IHI2, ILO, ILO2, JHI2, JLO2, lg_H, MW, NAS, NLOCT

  ! Read the columns JLO:JHI of the amplitudes of one case and symmetry that this process has on LURHS.
  ! With direct case H (HDIRect) case H is not on LURHS: the columns are those of the local part of its in-memory
  ! block (Schur_H_Handle), which has the same column distribution (RHS_DISTRIBUTION). A zero handle means that case H
  ! of the vector is zero or the block is empty (Schur_H_Handle aborts on a missing block), so the stripe is zero.

  NAS = NASUP(iSym,iCase)
  call RHS_DISTRIBUTION(NAS,NISUP(iSym,iCase),ILO,IHI,JLO,JHI)
  NLOCT = NAS*max(JHI-JLO+1,0)
  call mma_allocate(T_Stripe,[1,max(NAS,1)],[JLO,max(JHI,JLO)],Label='T_Stripe')
  if ((iCase >= iCaseH1) .and. (iCase <= iCaseH2) .and. (.not. HOnDisk)) then
    T_Stripe(:,:) = Zero
    lg_H = Schur_H_Handle(iSym,iCase,iVec)
    if ((lg_H == 0) .or. (NLOCT == 0)) return
    call RHS_ACCESS(NAS,NISUP(iSym,iCase),lg_H,ILO2,IHI2,JLO2,JHI2,MW)
    if ((JLO2 /= JLO) .or. (JHI2 /= JHI) .or. ((IHI2-ILO2+1) /= NAS)) &
      call SysAbendMsg('Get_Stripe','The local part of an in-memory case-H block is not the stripe of this process',' ')
    call DCopy_(NLOCT,DBL_MB(MW),1,T_Stripe,1)
    call RHS_RELEASE(lg_H,ILO2,IHI2,JLO2,JHI2)
    return
  end if
  IDISK = IOFFRHS(iSym,iCase)
  if (NLOCT > 0) call DDAFILE(LURHS(iVec),2,T_Stripe,NLOCT,IDISK)

end subroutine Get_Stripe

!-----------------------------------------------------------------------

subroutine Pair_Rects(ISYA,ISYC,NA,NC,JLOP,JHIP,JLOM,JHIM,IRLO,IRHI)

  integer(kind=iwp), intent(in) :: ISYA, ISYC, NA, NC, JLOP, JHIP, JLOM, JHIM
  integer(kind=iwp), intent(out) :: IRLO(2,2), IRHI(2,2)
  integer(kind=iwp) :: IQ, IQHI, IQLO, ISYAC, ISYQ, ISYR, JBASM, JBASP, NQ, NR, NRM, NRP
  logical(kind=iwp) :: OwnM, OwnP

  ! Returns the ranges of a and c that the kernels F and G loop over.
  ! The amplitude columns JLOP:JHIP (plus) and JLOM:JHIM (minus) of this process are pairs (a,c),
  ! and they are covered by at most two rectangles of a and c (two only when a and c have the same symmetry).
  ! IRLO(:,i) and IRHI(:,i) are the lower and upper bounds of a and c in the rectangle i, which is empty if IRLO > IRHI.

  ISYAC = Mul(ISYA,ISYC)
  NQ = NA
  NR = NC
  ISYQ = ISYA
  ISYR = ISYC
  if (ISYA < ISYC) then
    NQ = NC
    NR = NA
    ISYQ = ISYC
    ISYR = ISYA
  end if
  IQLO = NQ+1
  IQHI = 0
  do IQ=1,NQ
    NRP = NR
    NRM = NR
    if (ISYA == ISYC) then
      NRP = IQ
      NRM = IQ-1
    end if
    JBASP = KAGEB(IQ+NSES(ISYQ),1+NSES(ISYR))-NAGEBES(ISYAC)
    OwnP = (JBASP+NRP-1 >= JLOP) .and. (JBASP <= JHIP)
    OwnM = .false.
    if ((NRM > 0) .and. (JHIM >= JLOM)) then
      JBASM = KAGTB(IQ+NSES(ISYQ),1+NSES(ISYR))-NAGTBES(ISYAC)
      OwnM = (JBASM+NRM-1 >= JLOM) .and. (JBASM <= JHIM)
    end if
    if (OwnP .or. OwnM) then
      IQLO = min(IQLO,IQ)
      IQHI = max(IQHI,IQ)
    end if
  end do

  IRLO(:,:) = 1
  IRHI(:,:) = 0
  if (IQHI < IQLO) return
  if (ISYA == ISYC) then
    IRLO(:,1) = [IQLO,1]
    IRHI(:,1) = [IQHI,IQHI]
    IRLO(:,2) = [1,IQLO]
    IRHI(:,2) = [IQLO-1,IQHI]
  else if (ISYA > ISYC) then
    IRLO(:,1) = [IQLO,1]
    IRHI(:,1) = [IQHI,NC]
  else
    IRLO(:,1) = [1,IQLO]
    IRHI(:,1) = [NA,IQHI]
  end if

end subroutine Pair_Rects

!-----------------------------------------------------------------------

subroutine OLagNS_RI2(ITI,ITP,ITK,ITQ,iCase,nBra,nKet,Cho_Bra,Cho_Ket,Cho_BraD,Cho_KetD,iOff,NCHO)

  integer(kind=iwp), intent(in) :: ITI, ITP, ITK, ITQ, nBra, nKet, iOff, NCHO
  character(len=2), intent(in) :: iCase
  real(kind=wp), intent(in) :: Cho_Bra(nBra), Cho_Ket(nKet)
  real(kind=wp), intent(inout) :: Cho_BraD(nBra), Cho_KetD(nKet)
  integer(kind=iwp) :: ISYI, ISYK, ISYP, ISYQ, LBRASM, LKETSM, NBRASM, NI, NK, NKETSM, NP, NPI, NQ, NQK

  ! Loop over the symmetry blocks of the bra and the ket
  ! iOff+1:iOff+NCHO selects the columns (vectors) of the blocks used, all of them except for case N

  if (iPrGlb >= DEBUG) write(u6,*) 'Processing block '//iCase

  LBRASM = 1
  do ISYI=1,NSYM
    NI = NSH(ISYI,ITI)
    if (NI == 0) cycle
    ISYP = Mul(ISYI,JSYM)
    NP = NSH(ISYP,ITP)
    if (NP == 0) cycle
    NPI = NP*NI
    NBRASM = NPI*NV

    LKETSM = 1
    do ISYK=1,NSYM
      NK = NSH(ISYK,ITK)
      if (NK == 0) cycle
      ISYQ = Mul(ISYK,JSYM)
      NQ = NSH(ISYQ,ITQ)
      if (NQ == 0) cycle
      NQK = NQ*NK
      NKETSM = NQK*NV

      ! Cho_Bra and Cho_Ket are the same array for the cases B, F, H, N
      select case (iCase)
        case ('A')
          call OLagNS_RI_A(ISYI,ISYK,NP,NI,NQ,NK,Cho_Bra(LBRASM),Cho_Ket(LKETSM),Cho_BraD(LBRASM),Cho_KetD(LKETSM),NCHO)
        case ('B')
          call OLagNS_RI_B(ISYI,ISYK,NP,NI,NQ,NK,Cho_Bra(LBRASM),Cho_Ket(LKETSM),Cho_BraD(LBRASM),Cho_KetD(LKETSM),NCHO)
        case ('D1')
          call OLagNS_RI_D1(ISYI,ISYK,NP,NI,NQ,NK,Cho_Bra(LBRASM),Cho_Ket(LKETSM),Cho_BraD(LBRASM),Cho_KetD(LKETSM),NCHO)
        case ('H')
          call OLagNS_RI_H(ISYI,ISYK,NP,NI,NQ,NK,Cho_Bra(LBRASM),Cho_Ket(LKETSM),Cho_BraD(LBRASM),Cho_KetD(LKETSM),NCHO)
        case ('C')
          call OLagNS_RI_C(ISYI,ISYK,NP,NI,NQ,NK,Cho_Bra(LBRASM),Cho_Ket(LKETSM),Cho_BraD(LBRASM),Cho_KetD(LKETSM),NCHO)
        case ('F')
          call OLagNS_RI_F(ISYI,ISYK,NP,NI,NQ,NK,Cho_Bra(LBRASM),Cho_Ket(LKETSM),Cho_BraD(LBRASM),Cho_KetD(LKETSM),NCHO)
        case ('D2')
          call OLagNS_RI_D2(ISYI,ISYK,NP,NI,NQ,NK,Cho_Bra(LBRASM),Cho_Ket(LKETSM),Cho_BraD(LBRASM),Cho_KetD(LKETSM),NCHO)
        case ('G')
          call OLagNS_RI_G(ISYI,ISYK,NP,NI,NQ,NK,Cho_Bra(LBRASM),Cho_Ket(LKETSM),Cho_BraD(LBRASM),Cho_KetD(LKETSM),NCHO)
        case ('E')
          call OLagNS_RI_E(ISYI,ISYK,NP,NI,NQ,NK,Cho_Bra(LBRASM),Cho_Ket(LKETSM),Cho_BraD(LBRASM),Cho_KetD(LKETSM),NCHO)
        case ('N')
          call OLagNS_RI_N(ISYI,ISYK,NP,NI,NQ,NK,Cho_Bra(LBRASM+NPI*iOff),Cho_Ket(LKETSM+NQK*iOff),Cho_BraD(LBRASM+NPI*iOff), &
                           Cho_KetD(LKETSM+NQK*iOff),NCHO)
      end select

      LKETSM = LKETSM+NKETSM
    end do
    LBRASM = LBRASM+NBRASM
  end do

end subroutine OLagNS_RI2

!-----------------------------------------------------------------------
! Kernels. Each one forms the work array of OLagNS_RI (TJVX, ...) from the amplitude columns of this process,
! and adds its products with Cho_Ket and Cho_Bra to Cho_BraD and Cho_KetD.
!-----------------------------------------------------------------------

subroutine OLagNS_RI_A(ISYI,ISYK,NT,NJ,NV,NX,Cho_Bra,Cho_Ket,Cho_BraD,Cho_KetD,NCHO)

  integer(kind=iwp), intent(in) :: ISYI, ISYK, NT, NJ, NV, NX, NCHO
  real(kind=wp), intent(in) :: Cho_Bra(NT*NJ,NCHO), Cho_Ket(NV*NX,NCHO)
  real(kind=wp), intent(inout) :: Cho_BraD(NT*NJ,NCHO), Cho_KetD(NV*NX,NCHO)
  integer(kind=iwp) :: iDen, IJ, IJEND, IJSTA, ISYJ, ISYM, ISYT, ISYV, ISYX, IT, ITABS, IV, IVABS, IW, IX, JHI, JLO, NJMX, NJSZ, &
                       nOrbT
  real(kind=wp), allocatable :: TA(:,:), TAanti(:,:)
  real(kind=wp), pointer, contiguous :: TJVX(:,:,:,:)

  ISYJ = ISYI
  ISYX = ISYK
  ISYT = Mul(JSYM,ISYJ)
  ISYV = Mul(JSYM,ISYX)
  ISYM = ISYJ
  if (NINDEP(ISYM,1) == 0) return
  if (NTUV(ISYM)*NISH(ISYM) == 0) return

  call Get_Stripe(1,ISYM,IVECC2,TA,JLO,JHI)
  if (do_csf) call Get_Stripe(1,ISYM,7,TAanti,JLO,JHI)
  if (JHI >= JLO) then

    ! ONEADD contributions
    nOrbT = nFro(ISYT)+nIsh(ISYT)+nAsh(ISYT)+nSsh(ISYT)
    if ((ISYV == ISYX) .and. (IBGRP == 1)) then
      do IJ=JLO,JHI
        do IT=1,NT
          iDen = IT+nFro(ISYT)+nIsh(ISYT)+nOrbT*(IJ+nFro(ISYJ)-1)
          do IV=1,NV
            IVABS = IV+NAES(ISYV)
            IW = KTUV(IT+NAES(ISYT),IVABS,IVABS)-NTUVES(ISYM)
            DPT2C_(iDen) = DPT2C_(iDen)+Two*TA(IW,IJ)
            if (do_csf) DPT2Canti_(iDen) = DPT2Canti_(iDen)+Two*TAanti(IW,IJ)
          end do
        end do
      end do
    end if

    NJMX = max(1,NWRK/(NT*NV*NX))
    do IJSTA=JLO,JHI,NJMX
      IJEND = min(IJSTA+NJMX-1,JHI)
      NJSZ = IJEND-IJSTA+1
      TJVX(1:NT,1:NJSZ,1:NV,1:NX) => WRK(1:NT*NJSZ*NV*NX)
      do IX=1,NX
        do IV=1,NV
          do IJ=IJSTA,IJEND
            do IT=1,NT
              ITABS = IT+NAES(ISYT)
              TJVX(IT,IJ-IJSTA+1,IV,IX) = TA(KTUV(ITABS,IV+NAES(ISYV),IX+NAES(ISYX))-NTUVES(ISYM),IJ)
            end do
          end do
        end do
      end do
      call DGEMM_('T','N',NV*NX,NCHO,NT*NJSZ,One,TJVX,NT*NJSZ,Cho_Bra(1+NT*(IJSTA-1),1),NT*NJ,One,Cho_KetD,NV*NX)
      call DGEMM_('N','N',NT*NJSZ,NCHO,NV*NX,One,TJVX,NT*NJSZ,Cho_Ket,NV*NX,One,Cho_BraD(1+NT*(IJSTA-1),1),NT*NJ)
    end do
    nullify(TJVX)
  end if
  call mma_deallocate(TA)
  if (do_csf) call mma_deallocate(TAanti)

end subroutine OLagNS_RI_A

!-----------------------------------------------------------------------

subroutine OLagNS_RI_B(ISYI,ISYK,NT,NJ,NV,NL,Cho_Bra,Cho_Ket,Cho_BraD,Cho_KetD,NCHO)

  integer(kind=iwp), intent(in) :: ISYI, ISYK, NT, NJ, NV, NL, NCHO
  real(kind=wp), intent(in) :: Cho_Bra(NT*NJ,NCHO), Cho_Ket(NV*NL,NCHO)
  real(kind=wp), intent(inout) :: Cho_BraD(NT*NJ,NCHO), Cho_KetD(NV*NL,NCHO)
  integer(kind=iwp) :: IJ, IJABS, IL, ILABS, ILEND, ILHI, ILL, ILLO, ILSTA, ISYJ, ISYL, ISYM, ISYT, ISYV, IT, ITABS, IV, IVABS, &
                       IVMAX, JHIM, JHIP, JLOM, JLOP, NLMX, NLSZ, NWBM, NWBP
  real(kind=wp) :: SCL, SCL1
  logical(kind=iwp) :: HasM, HasP
  integer(kind=iwp), allocatable :: ICM(:), ICP(:)
  real(kind=wp), allocatable :: TBM(:,:), TBP(:,:)
  real(kind=wp), pointer, contiguous :: TJVL(:,:,:)

  ISYJ = ISYI
  ISYL = ISYK
  ISYT = Mul(JSYM,ISYJ)
  ISYV = Mul(JSYM,ISYL)
  if (ISYT < ISYV) return
  ISYM = Mul(ISYJ,ISYL)

  NWBP = 0
  NWBM = 0
  if (NINDEP(ISYM,2) > 0) NWBP = NTGEU(ISYM)*NIGEJ(ISYM)
  if (NINDEP(ISYM,3) > 0) NWBM = NTGTU(ISYM)*NIGTJ(ISYM)
  if (max(NWBP,NWBM) <= 0) return

  JLOP = 1
  JHIP = 0
  JLOM = 1
  JHIM = 0
  if (NWBP > 0) call Get_Stripe(2,ISYM,IVECC2,TBP,JLOP,JHIP)
  if (NWBM > 0) call Get_Stripe(3,ISYM,IVECC2,TBM,JLOM,JHIM)
  HasP = (NWBP > 0) .and. (JHIP >= JLOP)
  HasM = (NWBM > 0) .and. (JHIM >= JLOM)

  if (HasP .or. HasM) then
    call mma_allocate(ICP,NL,Label='ICP')
    call mma_allocate(ICM,NL,Label='ICM')
    NLMX = max(1,NWRK/(NV*NT))
    do IJ=1,NJ
      IJABS = IJ+NIES(ISYJ)
      ! columns of the pair (j,l) for every l, 0 if they are not in this stripe
      ILLO = NL+1
      ILHI = 0
      do IL=1,NL
        ILABS = IL+NIES(ISYL)
        ICP(IL) = 0
        ICM(IL) = 0
        if (HasP) ICP(IL) = KIGEJ(max(IJABS,ILABS),min(IJABS,ILABS))-NIGEJES(ISYM)
        if ((ICP(IL) < JLOP) .or. (ICP(IL) > JHIP)) ICP(IL) = 0
        if (HasM .and. (IJABS /= ILABS)) ICM(IL) = KIGTJ(max(IJABS,ILABS),min(IJABS,ILABS))-NIGTJES(ISYM)
        if ((ICM(IL) < JLOM) .or. (ICM(IL) > JHIM)) ICM(IL) = 0
        if ((ICP(IL) > 0) .or. (ICM(IL) > 0)) then
          ILLO = min(ILLO,IL)
          ILHI = max(ILHI,IL)
        end if
      end do
      if (ILHI < ILLO) cycle

      do ILSTA=ILLO,ILHI,NLMX
        ILEND = min(ILSTA+NLMX-1,ILHI)
        NLSZ = ILEND-ILSTA+1
        TJVL(1:NV,1:NLSZ,1:NT) => WRK(1:NV*NLSZ*NT)
        TJVL(:,:,:) = Zero
        do IL=ILSTA,ILEND
          ILL = IL-ILSTA+1
          ILABS = IL+NIES(ISYL)
          do IT=1,NT
            ITABS = IT+NAES(ISYT)
            if (ICP(IL) > 0) then
              IVMAX = NV
              if (ISYV == ISYT) IVMAX = IT
              do IV=1,IVMAX
                IVABS = IV+NAES(ISYV)
                SCL1 = Half
                if (ITABS == IVABS) SCL1 = Quart
                SCL = SCL1
                if (IJABS == ILABS) SCL = SQ2*SCL1
                TJVL(IV,ILL,IT) = TJVL(IV,ILL,IT)+SCL*TBP(KTGEU(ITABS,IVABS)-NTGEUES(ISYM),ICP(IL))
              end do
            end if
            if (ICM(IL) > 0) then
              IVMAX = NV
              if (ISYV == ISYT) IVMAX = IT-1
              SCL = Half
              if (IJABS < ILABS) SCL = -Half
              do IV=1,IVMAX
                IVABS = IV+NAES(ISYV)
                TJVL(IV,ILL,IT) = TJVL(IV,ILL,IT)+SCL*TBM(KTGTU(ITABS,IVABS)-NTGTUES(ISYM),ICM(IL))
              end do
            end if
          end do
        end do
        call DGEMM_('T','N',NT,NCHO,NV*NLSZ,One,TJVL,NV*NLSZ,Cho_Ket(1+NV*(ILSTA-1),1),NV*NL,One,Cho_BraD(1+NT*(IJ-1),1),NT*NJ)
        call DGEMM_('N','N',NV*NLSZ,NCHO,NT,One,TJVL,NV*NLSZ,Cho_Bra(1+NT*(IJ-1),1),NT*NJ,One,Cho_KetD(1+NV*(ILSTA-1),1),NV*NL)
      end do
    end do
    nullify(TJVL)
    call mma_deallocate(ICP)
    call mma_deallocate(ICM)
  end if
  if (allocated(TBP)) call mma_deallocate(TBP)
  if (allocated(TBM)) call mma_deallocate(TBM)

end subroutine OLagNS_RI_B

!-----------------------------------------------------------------------

subroutine OLagNS_RI_C(ISYI,ISYK,NA,NU,NV,NX,Cho_Bra,Cho_Ket,Cho_BraD,Cho_KetD,NCHO)

  integer(kind=iwp), intent(in) :: ISYI, ISYK, NA, NU, NV, NX, NCHO
  real(kind=wp), intent(in) :: Cho_Bra(NA*NU,NCHO), Cho_Ket(NV*NX,NCHO)
  real(kind=wp), intent(inout) :: Cho_BraD(NA*NU,NCHO), Cho_KetD(NV*NX,NCHO)
  integer(kind=iwp) :: IA, IAEND, IASTA, iDen, IROFF, ISYA, ISYM, ISYU, ISYV, ISYX, IU, IV, IVX, IW, IY, JHI, JLO, NAMX, NASZ, &
                       nOrbA, NVX
  real(kind=wp) :: Val
  real(kind=wp), allocatable :: TC(:,:), TCanti(:,:)
  real(kind=wp), pointer, contiguous :: AUVX(:,:)

  ISYU = ISYI
  ISYX = ISYK
  ISYA = Mul(JSYM,ISYU)
  ISYV = Mul(JSYM,ISYX)
  ISYM = ISYA
  if (NINDEP(ISYM,4) == 0) return
  if (NTUV(ISYM)*NSSH(ISYM) == 0) return

  call Get_Stripe(4,ISYM,IVECC2,TC,JLO,JHI)
  if (do_csf) call Get_Stripe(4,ISYM,7,TCanti,JLO,JHI)
  if (JHI >= JLO) then
    NVX = NV*NX
    IROFF = KTUV(1+NAES(ISYU),1+NAES(ISYV),1+NAES(ISYX))-NTUVES(ISYM)-1
    nOrbA = nFro(ISYA)+nIsh(ISYA)+nAsh(ISYA)+nSsh(ISYA)

    ! ONEADD contributions
    if ((ISYV == ISYX) .and. (IBGRP == 1)) then
      do IA=JLO,JHI
        do IU=1,NU
          iDen = IA+nFro(ISYA)+nIsh(ISYA)+nAsh(ISYA)+nOrbA*(IU+nFro(ISYU)+nIsh(ISYU)-1)
          do IV=1,NV
            IW = KTUV(IU+NAES(ISYU),IV+NAES(ISYV),IV+NAES(ISYV))-NTUVES(ISYM)
            DPT2C_(iDen) = DPT2C_(iDen)+Two*TC(IW,IA)
            if (do_csf) DPT2Canti_(iDen) = DPT2Canti_(iDen)+Two*TCanti(IW,IA)
          end do
        end do
      end do
    end if

    NAMX = max(1,NWRK/NVX)
    do IU=1,NU
      do IASTA=JLO,JHI,NAMX
        IAEND = min(IASTA+NAMX-1,JHI)
        NASZ = IAEND-IASTA+1
        AUVX(1:NASZ,1:NVX) => WRK(1:NASZ*NVX)
        do IVX=1,NVX
          do IA=IASTA,IAEND
            AUVX(IA-IASTA+1,IVX) = TC(IROFF+IU+NU*(IVX-1),IA)
          end do
        end do
        ! the ONEADD term goes to AUVX(a,x,u,x) as well
        if ((ISYV == ISYX) .and. (ISYU == ISYX)) then
          do IV=1,NV
            do IA=IASTA,IAEND
              Val = Zero
              do IY=1,NV
                IW = KTUV(IV+NAES(ISYU),IY+NAES(ISYV),IY+NAES(ISYV))-NTUVES(ISYM)
                Val = Val+TC(IW,IA)
              end do
              AUVX(IA-IASTA+1,IV+NV*(IU-1)) = AUVX(IA-IASTA+1,IV+NV*(IU-1))-SCLNEL*Val
            end do
          end do
        end if
        call DGEMM_('N','N',NASZ,NCHO,NVX,One,AUVX,NASZ,Cho_Ket,NVX,One,Cho_BraD(IASTA+NA*(IU-1),1),NA*NU)
        call DGEMM_('T','N',NVX,NCHO,NASZ,One,AUVX,NASZ,Cho_Bra(IASTA+NA*(IU-1),1),NA*NU,One,Cho_KetD,NVX)
      end do
    end do
    nullify(AUVX)
  end if
  call mma_deallocate(TC)
  if (do_csf) call mma_deallocate(TCanti)

end subroutine OLagNS_RI_C

!-----------------------------------------------------------------------

subroutine OLagNS_RI_D1(ISYI,ISYK,NA,NJ,NV,NX,Cho_Bra,Cho_Ket,Cho_BraD,Cho_KetD,NCHO)

  integer(kind=iwp), intent(in) :: ISYI, ISYK, NA, NJ, NV, NX, NCHO
  real(kind=wp), intent(in) :: Cho_Bra(NA*NJ,NCHO), Cho_Ket(NV*NX,NCHO)
  real(kind=wp), intent(inout) :: Cho_BraD(NA*NJ,NCHO), Cho_KetD(NV*NX,NCHO)
  integer(kind=iwp) :: IA, IAEND, IAHI, IALO, IASTA, iDen, IJ, IOFFD, IROFF, ISA, ISYA, ISYJ, ISYM, ISYV, ISYX, IV, IW, JHI, JLO, &
                       NAMX, NASZ, nOrbA, NVX
  real(kind=wp), allocatable :: TD(:,:), TDanti(:,:)
  real(kind=wp), pointer, contiguous :: AJVX(:,:)

  ISYJ = ISYI
  ISYX = ISYK
  ISYA = Mul(JSYM,ISYJ)
  ISYV = Mul(JSYM,ISYX)
  ISYM = JSYM
  if (NINDEP(ISYM,5) == 0) return
  if (2*NTU(ISYM)*NISUP(ISYM,5) == 0) return

  IOFFD = 0
  do ISA=1,NSYM
    if (ISA == ISYA) exit
    IOFFD = IOFFD+NSSH(ISA)*NISH(Mul(ISA,ISYM))
  end do
  IROFF = KTU(1+NAES(ISYV),1+NAES(ISYX))-NTUES(ISYM)-1
  NVX = NV*NX

  call Get_Stripe(5,ISYM,IVECC2,TD,JLO,JHI)
  if (do_csf) call Get_Stripe(5,ISYM,7,TDanti,JLO,JHI)
  if (JHI >= JLO) then
    nOrbA = nFro(ISYA)+nIsh(ISYA)+nAsh(ISYA)+nSsh(ISYA)
    NAMX = max(1,NWRK/NVX)
    do IJ=1,NJ
      ! the a of this j in the stripe
      IALO = 1+max(JLO-IOFFD-IJ+NJ-1,0)/NJ
      IAHI = 0
      if (JHI >= IOFFD+IJ) IAHI = min(1+(JHI-IOFFD-IJ)/NJ,NA)
      if (IAHI < IALO) cycle

      ! ONEADD contributions
      if ((ISYV == ISYX) .and. (IBGRP == 1)) then
        do IA=IALO,IAHI
          iDen = IA+nFro(ISYA)+nIsh(ISYA)+nAsh(ISYA)+nOrbA*(IJ+nFro(ISYJ)-1)
          do IV=1,NV
            IW = KTU(IV+NAES(ISYV),IV+NAES(ISYV))-NTUES(ISYM)
            DPT2C_(iDen) = DPT2C_(iDen)+Two*TD(IW,IOFFD+IJ+NJ*(IA-1))
            if (do_csf) DPT2Canti_(iDen) = DPT2Canti_(iDen)+Two*TDanti(IW,IOFFD+IJ+NJ*(IA-1))
          end do
        end do
      end if

      do IASTA=IALO,IAHI,NAMX
        IAEND = min(IASTA+NAMX-1,IAHI)
        NASZ = IAEND-IASTA+1
        AJVX(1:NVX,1:NASZ) => WRK(1:NVX*NASZ)
        do IA=IASTA,IAEND
          AJVX(1:NVX,IA-IASTA+1) = TD(IROFF+1:IROFF+NVX,IOFFD+IJ+NJ*(IA-1))
        end do
        call DGEMM_('T','N',NASZ,NCHO,NVX,One,AJVX,NVX,Cho_Ket,NVX,One,Cho_BraD(IASTA+NA*(IJ-1),1),NA*NJ)
        call DGEMM_('N','N',NVX,NCHO,NASZ,One,AJVX,NVX,Cho_Bra(IASTA+NA*(IJ-1),1),NA*NJ,One,Cho_KetD,NVX)
      end do
    end do
    nullify(AJVX)
  end if
  call mma_deallocate(TD)
  if (do_csf) call mma_deallocate(TDanti)

end subroutine OLagNS_RI_D1

!-----------------------------------------------------------------------

subroutine OLagNS_RI_D2(ISYI,ISYK,NA,NU,NV,NL,Cho_Bra,Cho_Ket,Cho_BraD,Cho_KetD,NCHO)

  integer(kind=iwp), intent(in) :: ISYI, ISYK, NA, NU, NV, NL, NCHO
  real(kind=wp), intent(in) :: Cho_Bra(NA*NU,NCHO), Cho_Ket(NV*NL,NCHO)
  real(kind=wp), intent(inout) :: Cho_BraD(NA*NU,NCHO), Cho_KetD(NV*NL,NCHO)
  integer(kind=iwp) :: IA, IAEND, IAHI, IALO, IASTA, IL, IOFFD, IROFF, ISA, ISYA, ISYL, ISYM, ISYU, ISYV, IU, JHI, JLO, NAMX, &
                       NAS1, NASZ
  real(kind=wp), allocatable :: TD(:,:)
  real(kind=wp), pointer, contiguous :: AUVL(:,:,:)

  ISYU = ISYI
  ISYL = ISYK
  ISYA = Mul(JSYM,ISYU)
  ISYV = Mul(JSYM,ISYL)
  ISYM = Mul(ISYU,ISYV)
  if (NINDEP(ISYM,5) == 0) return
  NAS1 = NTU(ISYM)
  if (2*NAS1*NISUP(ISYM,5) == 0) return

  IOFFD = 0
  do ISA=1,NSYM
    if (ISA == ISYA) exit
    IOFFD = IOFFD+NSSH(ISA)*NISH(Mul(ISA,ISYM))
  end do
  IROFF = NAS1+KTU(1+NAES(ISYV),1+NAES(ISYU))-NTUES(ISYM)-1

  call Get_Stripe(5,ISYM,IVECC2,TD,JLO,JHI)
  if (JHI >= JLO) then
    NAMX = max(1,NWRK/(NV*NU))
    do IL=1,NL
      ! the a of this l in the stripe
      IALO = 1+max(JLO-IOFFD-IL+NL-1,0)/NL
      IAHI = 0
      if (JHI >= IOFFD+IL) IAHI = min(1+(JHI-IOFFD-IL)/NL,NA)
      do IASTA=IALO,IAHI,NAMX
        IAEND = min(IASTA+NAMX-1,IAHI)
        NASZ = IAEND-IASTA+1
        AUVL(1:NV,1:NU,1:NASZ) => WRK(1:NV*NU*NASZ)
        do IA=IASTA,IAEND
          do IU=1,NU
            AUVL(1:NV,IU,IA-IASTA+1) = TD(IROFF+NV*(IU-1)+1:IROFF+NV*IU,IOFFD+IL+NL*(IA-1))
          end do
        end do
        do IU=1,NU
          call DGEMM_('T','N',NASZ,NCHO,NV,One,AUVL(:,IU:,1),NV*NU,Cho_Ket(1+NV*(IL-1),1),NV*NL, &
                      One,Cho_BraD(IASTA+NA*(IU-1),1),NA*NU)
          call DGEMM_('N','N',NV,NCHO,NASZ,One,AUVL(:,IU:,1),NV*NU,Cho_Bra(IASTA+NA*(IU-1),1),NA*NU, &
                      One,Cho_KetD(1+NV*(IL-1),1),NV*NL)
        end do
      end do
    end do
    nullify(AUVL)
  end if
  call mma_deallocate(TD)

end subroutine OLagNS_RI_D2

!-----------------------------------------------------------------------

subroutine OLagNS_RI_E(ISYI,ISYK,NA,NJ,NV,NL,Cho_Bra,Cho_Ket,Cho_BraD,Cho_KetD,NCHO)

  integer(kind=iwp), intent(in) :: ISYI, ISYK, NA, NJ, NV, NL, NCHO
  real(kind=wp), intent(in) :: Cho_Bra(NA*NJ,NCHO), Cho_Ket(NV*NL,NCHO)
  real(kind=wp), intent(inout) :: Cho_BraD(NA*NJ,NCHO), Cho_KetD(NV*NL,NCHO)
  integer(kind=iwp) :: IA, IAEND, IAHI, IALO, IASTA, IJ, IJABS, IL, ILABS, ILEND, ILHI, ILL, ILLO, ILSTA, IOFFM, IOFFP, ISA, ISIJ, &
                       ISYA, ISYJ, ISYJL, ISYL, ISYM, JHIM, JHIP, JLOM, JLOP, NAMX, NAS, NASZ, NLMX, NLSZ, NWEM, NWEP
  real(kind=wp) :: SCLM, SCLP
  integer(kind=iwp), allocatable :: JBASM(:), JBASP(:)
  real(kind=wp), allocatable :: TEM(:,:), TEP(:,:)
  real(kind=wp), pointer, contiguous :: AJVL(:,:)

  ISYJ = ISYI
  ISYL = ISYK
  ISYA = Mul(JSYM,ISYJ)
  ISYM = Mul(JSYM,ISYL)
  ISYJL = Mul(ISYJ,ISYL)

  IOFFP = 0
  IOFFM = 0
  do ISA=1,NSYM
    if (ISA == ISYA) exit
    ISIJ = Mul(ISA,ISYM)
    IOFFP = IOFFP+NSSH(ISA)*NIGEJ(ISIJ)
    IOFFM = IOFFM+NSSH(ISA)*NIGTJ(ISIJ)
  end do

  NAS = NASH(ISYM)
  NWEP = NAS*NISUP(ISYM,6)
  NWEM = NAS*NISUP(ISYM,7)
  if (NWEP+NWEM == 0) return
  if (NINDEP(ISYM,6) == 0) NWEP = 0
  if (NINDEP(ISYM,7) == 0) NWEM = 0
  JLOP = 1
  JHIP = 0
  JLOM = 1
  JHIM = 0
  if (NWEP > 0) call Get_Stripe(6,ISYM,IVECC2,TEP,JLOP,JHIP)
  if (NWEM > 0) call Get_Stripe(7,ISYM,IVECC2,TEM,JLOM,JHIM)

  if ((JHIP >= JLOP) .or. (JHIM >= JLOM)) then
    call mma_allocate(JBASP,NL,Label='JBASP')
    call mma_allocate(JBASM,NL,Label='JBASM')
    do IJ=1,NJ
      IJABS = IJ+NIES(ISYJ)
      ! the columns of (a,(j,l)) are base+a, which is outside the stripe when no a fits
      IALO = NA+1
      IAHI = 0
      ILLO = NL+1
      ILHI = 0
      do IL=1,NL
        ILABS = IL+NIES(ISYL)
        JBASP(IL) = IOFFP+NA*(KIGEJ(max(IJABS,ILABS),min(IJABS,ILABS))-NIGEJES(ISYJL)-1)
        JBASM(IL) = JHIM
        if (IJABS /= ILABS) JBASM(IL) = IOFFM+NA*(KIGTJ(max(IJABS,ILABS),min(IJABS,ILABS))-NIGTJES(ISYJL)-1)
        if (max(1,JLOP-JBASP(IL)) <= min(NA,JHIP-JBASP(IL))) then
          IALO = min(IALO,max(1,JLOP-JBASP(IL)))
          IAHI = max(IAHI,min(NA,JHIP-JBASP(IL)))
          ILLO = min(ILLO,IL)
          ILHI = max(ILHI,IL)
        end if
        if (max(1,JLOM-JBASM(IL)) <= min(NA,JHIM-JBASM(IL))) then
          IALO = min(IALO,max(1,JLOM-JBASM(IL)))
          IAHI = max(IAHI,min(NA,JHIM-JBASM(IL)))
          ILLO = min(ILLO,IL)
          ILHI = max(ILHI,IL)
        end if
      end do
      if (IAHI < IALO) cycle

      NAMX = min(IAHI-IALO+1,max(1,NWRK/NV))
      NLMX = max(1,NWRK/(NV*NAMX))
      do IASTA=IALO,IAHI,NAMX
        IAEND = min(IASTA+NAMX-1,IAHI)
        NASZ = IAEND-IASTA+1
        do ILSTA=ILLO,ILHI,NLMX
          ILEND = min(ILSTA+NLMX-1,ILHI)
          NLSZ = ILEND-ILSTA+1
          AJVL(1:NV*NLSZ,1:NASZ) => WRK(1:NV*NLSZ*NASZ)
          AJVL(:,:) = Zero
          do IL=ILSTA,ILEND
            ILL = IL-ILSTA+1
            ILABS = IL+NIES(ISYL)
            SCLP = SQH
            if (IJABS == ILABS) SCLP = One
            SCLM = SQ32
            if (IJABS < ILABS) SCLM = -SQ32
            do IA=IASTA,IAEND
              if ((JBASP(IL)+IA >= JLOP) .and. (JBASP(IL)+IA <= JHIP)) &
                AJVL(1+NV*(ILL-1):NV*ILL,IA-IASTA+1) = AJVL(1+NV*(ILL-1):NV*ILL,IA-IASTA+1)+SCLP*TEP(1:NV,JBASP(IL)+IA)
              if ((JBASM(IL)+IA >= JLOM) .and. (JBASM(IL)+IA <= JHIM)) &
                AJVL(1+NV*(ILL-1):NV*ILL,IA-IASTA+1) = AJVL(1+NV*(ILL-1):NV*ILL,IA-IASTA+1)+SCLM*TEM(1:NV,JBASM(IL)+IA)
            end do
          end do
          call DGEMM_('T','N',NASZ,NCHO,NV*NLSZ,One,AJVL,NV*NLSZ,Cho_Ket(1+NV*(ILSTA-1),1),NV*NL, &
                      One,Cho_BraD(IASTA+NA*(IJ-1),1),NA*NJ)
          call DGEMM_('N','N',NV*NLSZ,NCHO,NASZ,One,AJVL,NV*NLSZ,Cho_Bra(IASTA+NA*(IJ-1),1),NA*NJ, &
                      One,Cho_KetD(1+NV*(ILSTA-1),1),NV*NL)
        end do
      end do
    end do
    nullify(AJVL)
    call mma_deallocate(JBASP)
    call mma_deallocate(JBASM)
  end if
  if (allocated(TEP)) call mma_deallocate(TEP)
  if (allocated(TEM)) call mma_deallocate(TEM)

end subroutine OLagNS_RI_E

!-----------------------------------------------------------------------

subroutine OLagNS_RI_F(ISYI,ISYK,NA,NU,NC,NX,Cho_Bra,Cho_Ket,Cho_BraD,Cho_KetD,NCHO)

  integer(kind=iwp), intent(in) :: ISYI, ISYK, NA, NU, NC, NX, NCHO
  real(kind=wp), intent(in) :: Cho_Bra(NA*NU,NCHO), Cho_Ket(NC*NX,NCHO)
  real(kind=wp), intent(inout) :: Cho_BraD(NA*NU,NCHO), Cho_KetD(NC*NX,NCHO)
  integer(kind=iwp) :: IA, IAABS, IAEND, IAHI, IALO, IASTA, IC, ICABS, ICHI, ICLO, ICOLM, ICOLP, IR, IRHI(2,2), IRLO(2,2), ISYA, &
                       ISYC, ISYM, ISYU, ISYX, IU, IUABS, IW1M, IW1P, IX, IXABS, IXMAXM, IXMAXP, JHIM, JHIP, JLOM, JLOP, NAMX, &
                       NASZ, NCSZ, NWFM, NWFP
  real(kind=wp) :: SCL, SCL1, VAL
  logical(kind=iwp) :: HasM, HasP
  real(kind=wp), allocatable :: TFM(:,:), TFP(:,:)
  real(kind=wp), pointer, contiguous :: AUCX(:,:)

  ISYU = ISYI
  ISYX = ISYK
  if (ISYU < ISYX) return
  ISYA = Mul(JSYM,ISYU)
  ISYC = Mul(JSYM,ISYX)
  ISYM = Mul(ISYU,ISYX)

  NWFP = 0
  NWFM = 0
  if (NINDEP(ISYM,8) > 0) NWFP = NTGEU(ISYM)*NAGEB(ISYM)
  if (NINDEP(ISYM,9) > 0) NWFM = NTGTU(ISYM)*NAGTB(ISYM)
  if (NWFP+NWFM <= 0) return

  JLOP = 1
  JHIP = 0
  JLOM = 1
  JHIM = 0
  if (NWFP > 0) call Get_Stripe(8,ISYM,IVECC2,TFP,JLOP,JHIP)
  if (NWFM > 0) call Get_Stripe(9,ISYM,IVECC2,TFM,JLOM,JHIM)
  HasP = (NWFP > 0) .and. (JHIP >= JLOP)
  HasM = (NWFM > 0) .and. (JHIM >= JLOM)

  if (HasP .or. HasM) then
    ! the cells (a,c) of the pairs in the stripe, as two rectangles
    call Pair_Rects(ISYA,ISYC,NA,NC,JLOP,JHIP,JLOM,JHIM,IRLO,IRHI)
    do IR=1,2
      IALO = IRLO(1,IR)
      IAHI = IRHI(1,IR)
      ICLO = IRLO(2,IR)
      ICHI = IRHI(2,IR)
      NCSZ = ICHI-ICLO+1
      if ((IAHI < IALO) .or. (NCSZ <= 0)) cycle
      NAMX = max(1,NWRK/NCSZ)
      do IU=1,NU
        IUABS = IU+NAES(ISYU)
        IXMAXP = NX
        IXMAXM = NX
        if (ISYU == ISYX) then
          IXMAXP = IU
          IXMAXM = IU-1
        end if
        do IX=1,max(IXMAXP,IXMAXM)
          IXABS = IX+NAES(ISYX)
          IW1P = KTGEU(IUABS,IXABS)-NTGEUES(ISYM)
          IW1M = KTGTU(IUABS,IXABS)-NTGTUES(ISYM)
          SCL1 = Half
          if (IUABS == IXABS) SCL1 = Quart
          do IASTA=IALO,IAHI,NAMX
            IAEND = min(IASTA+NAMX-1,IAHI)
            NASZ = IAEND-IASTA+1
            AUCX(1:NASZ,1:NCSZ) => WRK(1:NASZ*NCSZ)
            do IC=ICLO,ICHI
              ICABS = IC+NSES(ISYC)
              do IA=IASTA,IAEND
                IAABS = IA+NSES(ISYA)
                VAL = Zero
                if (HasP .and. (IX <= IXMAXP)) then
                  ICOLP = KAGEB(max(IAABS,ICABS),min(IAABS,ICABS))-NAGEBES(ISYM)
                  if ((ICOLP >= JLOP) .and. (ICOLP <= JHIP)) then
                    SCL = SCL1
                    if (IAABS == ICABS) SCL = SQ2*SCL1
                    VAL = SCL*TFP(IW1P,ICOLP)
                  end if
                end if
                if (HasM .and. (IX <= IXMAXM) .and. (IAABS /= ICABS)) then
                  ICOLM = KAGTB(max(IAABS,ICABS),min(IAABS,ICABS))-NAGTBES(ISYM)
                  if ((ICOLM >= JLOM) .and. (ICOLM <= JHIM)) then
                    SCL = -Half
                    if (IAABS < ICABS) SCL = Half
                    VAL = VAL+SCL*TFM(IW1M,ICOLM)
                  end if
                end if
                AUCX(IA-IASTA+1,IC-ICLO+1) = VAL
              end do
            end do
            call DGEMM_('N','N',NASZ,NCHO,NCSZ,One,AUCX,NASZ,Cho_Ket(ICLO+NC*(IX-1),1),NC*NX,One,Cho_BraD(IASTA+NA*(IU-1),1),NA*NU)
            call DGEMM_('T','N',NCSZ,NCHO,NASZ,One,AUCX,NASZ,Cho_Bra(IASTA+NA*(IU-1),1),NA*NU,One,Cho_KetD(ICLO+NC*(IX-1),1),NC*NX)
          end do
        end do
      end do
    end do
    nullify(AUCX)
  end if
  if (allocated(TFP)) call mma_deallocate(TFP)
  if (allocated(TFM)) call mma_deallocate(TFM)

end subroutine OLagNS_RI_F

!-----------------------------------------------------------------------

subroutine OLagNS_RI_G(ISYI,ISYK,NA,NU,NC,NL,Cho_Bra,Cho_Ket,Cho_BraD,Cho_KetD,NCHO)

  integer(kind=iwp), intent(in) :: ISYI, ISYK, NA, NU, NC, NL, NCHO
  real(kind=wp), intent(in) :: Cho_Bra(NA*NU,NCHO), Cho_Ket(NC*NL,NCHO)
  real(kind=wp), intent(inout) :: Cho_BraD(NA*NU,NCHO), Cho_KetD(NC*NL,NCHO)
  integer(kind=iwp) :: IA, IAABS, IAEND, IAHI, IALO, IASTA, IC, ICABS, ICHI, ICLO, ICOLM, ICOLP, IL, IOFFM, IOFFP, IPAIRM, IPAIRP, &
                       IPMHI, IPMLO, IPPHI, IPPLO, IR, IRHI(2,2), IRLO(2,2), ISI, ISYA, ISYAC, ISYC, ISYL, ISYM, ISYU, IU, JHIM, &
                       JHIP, JLOM, JLOP, NAMX, NAS, NASZ, NCSZ
  real(kind=wp) :: SCLM, SCLP
  logical(kind=iwp) :: HasM, HasP
  real(kind=wp), allocatable :: TGM(:,:), TGP(:,:)
  real(kind=wp), pointer, contiguous :: AUCL(:,:,:)

  ISYU = ISYI
  ISYL = ISYK
  ISYA = Mul(JSYM,ISYU)
  ISYC = Mul(JSYM,ISYL)
  ISYM = ISYU
  ISYAC = Mul(ISYA,ISYC)

  IOFFP = 0
  IOFFM = 0
  do ISI=1,ISYL-1
    IOFFP = IOFFP+NISH(ISI)*NAGEB(Mul(ISI,ISYM))
    IOFFM = IOFFM+NISH(ISI)*NAGTB(Mul(ISI,ISYM))
  end do

  NAS = NASH(ISYM)
  JLOP = 1
  JHIP = 0
  JLOM = 1
  JHIM = 0
  if ((NAS*NISUP(ISYM,10) > 0) .and. (NINDEP(ISYM,10) /= 0)) call Get_Stripe(10,ISYM,IVECC2,TGP,JLOP,JHIP)
  if ((NAS*NISUP(ISYM,11) > 0) .and. (NINDEP(ISYM,11) /= 0)) call Get_Stripe(11,ISYM,IVECC2,TGM,JLOM,JHIM)
  HasP = JHIP >= JLOP
  HasM = JHIM >= JLOM

  if (HasP .or. HasM) then
    do IL=1,NL
      ! the pairs (a,c) whose column (l,pair) is in the stripe
      IPPLO = 1
      IPPHI = 0
      IPMLO = 1
      IPMHI = 0
      if (HasP) then
        IPPLO = 1+max(JLOP-IOFFP-IL+NL-1,0)/NL
        if (JHIP >= IOFFP+IL) IPPHI = min(1+(JHIP-IOFFP-IL)/NL,NAGEB(ISYAC))
      end if
      if (HasM) then
        IPMLO = 1+max(JLOM-IOFFM-IL+NL-1,0)/NL
        if (JHIM >= IOFFM+IL) IPMHI = min(1+(JHIM-IOFFM-IL)/NL,NAGTB(ISYAC))
      end if
      call Pair_Rects(ISYA,ISYC,NA,NC,IPPLO,IPPHI,IPMLO,IPMHI,IRLO,IRHI)
      do IR=1,2
        IALO = IRLO(1,IR)
        IAHI = IRHI(1,IR)
        ICLO = IRLO(2,IR)
        ICHI = IRHI(2,IR)
        NCSZ = ICHI-ICLO+1
        if ((IAHI < IALO) .or. (NCSZ <= 0)) cycle
        NAMX = max(1,NWRK/(NCSZ*NU))
        do IASTA=IALO,IAHI,NAMX
          IAEND = min(IASTA+NAMX-1,IAHI)
          NASZ = IAEND-IASTA+1
          AUCL(1:NASZ,1:NCSZ,1:NU) => WRK(1:NASZ*NCSZ*NU)
          AUCL(:,:,:) = Zero
          do IC=ICLO,ICHI
            ICABS = IC+NSES(ISYC)
            do IA=IASTA,IAEND
              IAABS = IA+NSES(ISYA)
              IPAIRP = KAGEB(max(IAABS,ICABS),min(IAABS,ICABS))-NAGEBES(ISYAC)
              if ((IPAIRP >= IPPLO) .and. (IPAIRP <= IPPHI)) then
                ICOLP = IOFFP+IL+NL*(IPAIRP-1)
                SCLP = SQH
                if (IAABS == ICABS) SCLP = One
                AUCL(IA-IASTA+1,IC-ICLO+1,:) = SCLP*TGP(1:NU,ICOLP)
              end if
              if (IAABS /= ICABS) then
                IPAIRM = KAGTB(max(IAABS,ICABS),min(IAABS,ICABS))-NAGTBES(ISYAC)
                if ((IPAIRM >= IPMLO) .and. (IPAIRM <= IPMHI)) then
                  ICOLM = IOFFM+IL+NL*(IPAIRM-1)
                  SCLM = SQ32
                  if (IAABS < ICABS) SCLM = -SQ32
                  AUCL(IA-IASTA+1,IC-ICLO+1,:) = AUCL(IA-IASTA+1,IC-ICLO+1,:)+SCLM*TGM(1:NU,ICOLM)
                end if
              end if
            end do
          end do
          do IU=1,NU
            call DGEMM_('N','N',NASZ,NCHO,NCSZ,One,AUCL(:,:,IU),NASZ,Cho_Ket(ICLO+NC*(IL-1),1),NC*NL, &
                        One,Cho_BraD(IASTA+NA*(IU-1),1),NA*NU)
            call DGEMM_('T','N',NCSZ,NCHO,NASZ,One,AUCL(:,:,IU),NASZ,Cho_Bra(IASTA+NA*(IU-1),1),NA*NU, &
                        One,Cho_KetD(ICLO+NC*(IL-1),1),NC*NL)
          end do
        end do
      end do
    end do
    nullify(AUCL)
  end if
  if (allocated(TGP)) call mma_deallocate(TGP)
  if (allocated(TGM)) call mma_deallocate(TGM)

end subroutine OLagNS_RI_G

!-----------------------------------------------------------------------

subroutine OLagNS_RI_H(ISYI,ISYK,NA,NJ,NC,NL,Cho_Bra,Cho_Ket,Cho_BraD,Cho_KetD,NCHO)

  integer(kind=iwp), intent(in) :: ISYI, ISYK, NA, NJ, NC, NL, NCHO
  real(kind=wp), intent(in) :: Cho_Bra(NA*NJ,NCHO), Cho_Ket(NC*NL,NCHO)
  real(kind=wp), intent(inout) :: Cho_BraD(NA*NJ,NCHO), Cho_KetD(NC*NL,NCHO)
  integer(kind=iwp) :: IA, IAABS, IAGEC, IAGTC, IC, ICABS, IJ, IJABS, IL, ILABS, ILEND, ILHI, ILL, ILLO, ILMAXM, ILMAXP, ILSTA, &
                       ISYA, ISYC, ISYJ, ISYL, ISYM, JHIM, JHIP, JLOM, JLOP, NLMX, NLSZ, NWHM, NWHP
  real(kind=wp) :: SCL, SCL1
  logical(kind=iwp) :: HasM, HasP
  integer(kind=iwp), allocatable :: ICM(:), ICP(:)
  real(kind=wp), allocatable :: THM(:,:), THP(:,:)
  real(kind=wp), pointer, contiguous :: AJCL(:,:,:)

  ISYJ = ISYI
  ISYL = ISYK
  if (ISYJ < ISYL) return
  ISYA = Mul(JSYM,ISYJ)
  ISYC = Mul(JSYM,ISYL)
  ISYM = Mul(ISYA,ISYC)

  NWHP = NAGEB(ISYM)*NIGEJ(ISYM)
  if (NWHP == 0) return
  NWHM = NAGTB(ISYM)*NIGTJ(ISYM)
  JLOP = 1
  JHIP = 0
  JLOM = 1
  JHIM = 0
  if (NINDEP(ISYM,12) /= 0) call Get_Stripe(12,ISYM,IVECC2,THP,JLOP,JHIP)
  if ((NWHM > 0) .and. (NINDEP(ISYM,13) /= 0)) call Get_Stripe(13,ISYM,IVECC2,THM,JLOM,JHIM)
  HasP = JHIP >= JLOP
  HasM = JHIM >= JLOM

  if (HasP .or. HasM) then
    call mma_allocate(ICP,NL,Label='ICP')
    call mma_allocate(ICM,NL,Label='ICM')
    NLMX = max(1,NWRK/(NC*NA))
    do IJ=1,NJ
      IJABS = IJ+NIES(ISYJ)
      ! only l <= j is formed when the symmetries agree, the other half is the transpose
      ILMAXP = NL
      ILMAXM = NL
      if (ISYJ == ISYL) then
        ILMAXP = IJ
        ILMAXM = IJ-1
      end if
      ILLO = NL+1
      ILHI = 0
      do IL=1,NL
        ILABS = IL+NIES(ISYL)
        ICP(IL) = 0
        ICM(IL) = 0
        if (HasP .and. (IL <= ILMAXP)) ICP(IL) = KIGEJ(IJABS,ILABS)-NIGEJES(ISYM)
        if ((ICP(IL) < JLOP) .or. (ICP(IL) > JHIP)) ICP(IL) = 0
        if (HasM .and. (IL <= ILMAXM)) ICM(IL) = KIGTJ(IJABS,ILABS)-NIGTJES(ISYM)
        if ((ICM(IL) < JLOM) .or. (ICM(IL) > JHIM)) ICM(IL) = 0
        if ((ICP(IL) > 0) .or. (ICM(IL) > 0)) then
          ILLO = min(ILLO,IL)
          ILHI = max(ILHI,IL)
        end if
      end do
      if (ILHI < ILLO) cycle

      do ILSTA=ILLO,ILHI,NLMX
        ILEND = min(ILSTA+NLMX-1,ILHI)
        NLSZ = ILEND-ILSTA+1
        AJCL(1:NC,1:NLSZ,1:NA) => WRK(1:NC*NLSZ*NA)
        AJCL(:,:,:) = Zero
        do IL=ILSTA,ILEND
          ILL = IL-ILSTA+1
          ILABS = IL+NIES(ISYL)
          do IA=1,NA
            IAABS = IA+NSES(ISYA)
            do IC=1,NC
              ICABS = IC+NSES(ISYC)
              if (ICP(IL) > 0) then
                SCL1 = One
                if (IJABS == ILABS) SCL1 = SQH
                SCL = SCL1
                if (IAABS >= ICABS) then
                  IAGEC = KAGEB(IAABS,ICABS)-NAGEBES(ISYM)
                  if (IAABS == ICABS) SCL = SQ2*SCL1
                else
                  IAGEC = KAGEB(ICABS,IAABS)-NAGEBES(ISYM)
                end if
                AJCL(IC,ILL,IA) = AJCL(IC,ILL,IA)+SCL*THP(IAGEC,ICP(IL))
              end if
              if ((ICM(IL) > 0) .and. (IAABS /= ICABS)) then
                if (IAABS > ICABS) then
                  IAGTC = KAGTB(IAABS,ICABS)-NAGTBES(ISYM)
                  SCL = SQ3
                else
                  IAGTC = KAGTB(ICABS,IAABS)-NAGTBES(ISYM)
                  SCL = -SQ3
                end if
                AJCL(IC,ILL,IA) = AJCL(IC,ILL,IA)+SCL*THM(IAGTC,ICM(IL))
              end if
            end do
          end do
        end do
        call DGEMM_('T','N',NA,NCHO,NC*NLSZ,One,AJCL,NC*NLSZ,Cho_Ket(1+NC*(ILSTA-1),1),NC*NL,One,Cho_BraD(1+NA*(IJ-1),1),NA*NJ)
        call DGEMM_('N','N',NC*NLSZ,NCHO,NA,One,AJCL,NC*NLSZ,Cho_Bra(1+NA*(IJ-1),1),NA*NJ,One,Cho_KetD(1+NC*(ILSTA-1),1),NC*NL)
      end do
    end do
    nullify(AJCL)
    call mma_deallocate(ICP)
    call mma_deallocate(ICM)
  end if
  if (allocated(THP)) call mma_deallocate(THP)
  if (allocated(THM)) call mma_deallocate(THM)

end subroutine OLagNS_RI_H

!-----------------------------------------------------------------------

subroutine OLagNS_RI_N(ISYI,ISYK,NT,NU,NV,NX,Cho_Bra,Cho_Ket,Cho_BraD,Cho_KetD,NCHO)

  use BDerNEV, only: Gder

  integer(kind=iwp), intent(in) :: ISYI, ISYK, NT, NU, NV, NX, NCHO
  real(kind=wp), intent(in) :: Cho_Bra(NT*NU,NCHO), Cho_Ket(NV*NX,NCHO)
  real(kind=wp), intent(inout) :: Cho_BraD(NT*NU,NCHO), Cho_KetD(NV*NX,NCHO)

  if (ISYI < ISYK) return
  call DGEMM_('T','N',NV*NX,NCHO,NT*NU,Half,Gder(1,1,1,1),NT*NU,Cho_Bra,NT*NU,One,Cho_KetD,NV*NX)
  call DGEMM_('N','N',NT*NU,NCHO,NV*NX,Half,Gder(1,1,1,1),NT*NU,Cho_Ket,NV*NX,One,Cho_BraD,NT*NU)

end subroutine OLagNS_RI_N

end subroutine OLagNS_RI_Striped

#elif ! defined (EMPTY_FILES)

! Some compilers do not like empty files
#include "macros.fh"
dummy_empty_procedure(OLagNS_RI_Striped)

#endif
