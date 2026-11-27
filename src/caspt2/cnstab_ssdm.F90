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
! Copyright (C) 1994, Per Ake Malmqvist                                *
!***********************************************************************
!--------------------------------------------*
! 1994  PER-AAKE MALMQUIST                   *
! DEPARTMENT OF THEORETICAL CHEMISTRY        *
! UNIVERSITY OF LUND                         *
! SWEDEN                                     *
!--------------------------------------------*

subroutine CnstAB_SSDM(NBSQT,DPT2AO,SSDM)

use Symmetry_Info, only: Mul
use ChoVec_io, only: NVLOC_CHOBATCH
use Cholesky, only: InfVec, nnBstR
use ChoCASPT2, only: MaxVec_PT2, MXNVC, NCHSPC, NumCho_PT2
use caspt2_global, only: LuAPT2, LuGAMMA
use caspt2_module, only: NASHT, NBAS, NBAST, NBTCH, NBTCHES, NSYM
#ifdef _MOLCAS_MPP_
use Para_Info, only: Is_Real_Par, King, myRank, nProcs
#endif
use stdalloc, only: mma_allocate, mma_deallocate, mma_MaxDBLE
use Constants, only: Zero, One, Two
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: NBSQT
real(kind=wp), intent(in) :: DPT2AO(NBSQT), SSDM(NBSQT)
integer(kind=iwp) :: i, IBATCH, IBATCH_TOT, id, iHi, iLo, ILOC, INFO, iost, ipChoV(8), ipV1, ipV2, IRC, iSkip(8), iSym, iVec, j, &
                     JNUM, JRED, JRED1, JRED2, JREDC, JSTART, JV1, jVec, lRealName, MUSED, MXRED, nBasI, NBATCH, nScr, NUMV, &
                     NVECS_RED, NVMX, NVRD
logical(kind=iwp) :: is_error
character(len=4096) :: RealName
real(kind=wp) :: Dum(1)
real(kind=wp), allocatable :: A_PT2(:), ChoHalf(:,:), ChoRed(:), CHSPC(:), DChoHalf(:,:), Eig(:), EigS(:), Scr(:), V1(:), V2(:), &
                              Vec(:,:), VecS(:,:), WRK(:)
integer(kind=iwp), external :: isFreeUnit
real(kind=wp), external :: ddot_
#ifdef _MOLCAS_MPP_
integer(kind=iwp) :: JVG, KNUM, KV1, KV2, MaxMem, nChunk, nVecT
integer(kind=iwp), allocatable :: map2(:)
real(kind=wp), allocatable :: Buffer(:,:)
#endif

iSym = 1 !! iSym0

iSkip(1:nSym) = 1

nBasI = nBas(iSym)

call mma_allocate(A_PT2,MaxVec_PT2**2,Label='A_PT2')

! Read A_PT2 from LUAPT2
id = 0
call ddafile(LUAPT2,2,A_PT2,MaxVec_PT2**2,id)

!! Open B_PT2
call PrgmTranslate('GAMMA',RealName,lRealName)
LuGAMMA = isFreeUnit(LuGAMMA)
call MOLCAS_Open_Ext2(LuGamma,RealName(1:lRealName),'DIRECT','UNFORMATTED',iost,.true.,nBas(iSym)**2*8,'OLD',is_error)

call mma_allocate(CHSPC,NCHSPC,Label='CHSPC')
call mma_allocate(WRK,nBasT**2,Label='WRK')
!! V(P) = (mu nu|P)*D_{mu nu}
call mma_allocate(V1,MaxVec_PT2,Label='V1')
call mma_allocate(V2,MaxVec_PT2,Label='V2')
V1(:) = Zero
V2(:) = Zero

if (NUMCHO_PT2(iSym) == 0) return

!! SSDM is spanned by the active orbitals, so that it has at most nAshT non-zero eigenvalues.
!! SSDM = VecS*EigS*VecS^T
call mma_allocate(Vec,nBasI,nBasI,Label='Vec')
call mma_allocate(Eig,nBasI,Label='Eig')
call DCopy_(nBasI**2,SSDM,1,Vec,1)
call dsyev_('V','U',nBasI,Vec,nBasI,Eig,Dum,-1,INFO)
nScr = int(Dum(1))
call mma_allocate(Scr,nScr,Label='Scr')
call dsyev_('V','U',nBasI,Vec,nBasI,Eig,Scr,nScr,INFO)
call mma_deallocate(Scr)
call mma_allocate(EigS,nAshT,Label='EigS')
call mma_allocate(VecS,nBasI,nAshT,Label='VecS')
!! The eigenvalues are in ascending order, so the largest ones in magnitude are at the two ends.
iLo = 1
iHi = nBasI
do i=1,nAshT
  if (abs(Eig(iLo)) > abs(Eig(iHi))) then
    EigS(i) = Eig(iLo)
    VecS(:,i) = Vec(:,iLo)
    iLo = iLo+1
  else
    EigS(i) = Eig(iHi)
    VecS(:,i) = Vec(:,iHi)
    iHi = iHi-1
  end if
end do
call mma_deallocate(Vec)
call mma_deallocate(Eig)
#ifdef _MOLCAS_MPP_
!! The eigenvectors are not unique, so all the ranks use those of the master.
if (is_real_par()) then
  if (.not. King()) then
    EigS(:) = Zero
    VecS(:,:) = Zero
  end if
  call GADGOP(EigS,nAshT,'+')
  call GADGOP(VecS,nBasI*nAshT,'+')
end if
#endif

!! ChoHalf(mu a,P) = (mu nu|P)*VecS(nu,a), DChoHalf(mu a,P) = D_{mu rho}*ChoHalf(rho a,P)*EigS(a)
call mma_allocate(ChoHalf,nBasI*nAshT,NumCho_PT2(iSym),Label='ChoHalf')
call mma_allocate(DChoHalf,nBasI*nAshT,NumCho_PT2(iSym),Label='DChoHalf')

! the most vectors in one batch
NVMX = maxval(NVLOC_CHOBATCH(NBTCHES(iSym)+1:NBTCHES(iSym)+NBTCH(iSym)))
! For the reduced vectors: use up to 90% of the free memory
call mma_MaxDBLE(MXRED)
call mma_allocate(ChoRed,max(min(nnBstR(iSym,1)*NVMX,int(0.9_wp*MXRED,kind=iwp)),nnBstR(iSym,1)),Label='ChoRed')

!ipnt = ip_InfVec+MaxVec_PT2*(1+InfVec_N2_PT2*(iSym-1))
!JRED1 = iWork(ipnt)
!JRED2 = iWork(ipnt-1+NumCho_PT2(iSym))
JRED1 = InfVec(1,2,iSym)
JRED2 = InfVec(NumCho_PT2(iSym),2,iSym)

#ifdef _MOLCAS_MPP_
if (is_real_par()) then
  call mma_allocate(MAP2,nProcs,Label='MAP2')
  MAP2(:) = 0
  MAP2(myRank+1) = sum(NumCho_PT2(1:nSym)) ! MJRED2-JRED1+1
  call GAIGOP(MAP2,NPROCS,'+')

  do i=nprocs,2,-1
    map2(i) = sum(map2(1:i-1))+1
  end do
  map2(1) = 1
  ipV1 = map2(myRank+1)
  ipV2 = map2(myRank+1)
else
#endif
  ipV1 = 1
  ipV2 = 1
#ifdef _MOLCAS_MPP_
end if
#endif

!! Prepare density matrix
!! subtract the state-averaged density matrix

IBATCH_TOT = NBTCHES(iSym)

! Loop over JRED
do JRED=JRED1,JRED2

  call Cho_X_nVecRS(JRED,iSym,JSTART,NVECS_RED)
  if (NVECS_RED == 0) cycle

  ILOC = 3
  call CHO_X_SETRED(IRC,ILOC,JRED)
  ! For a reduced set, the structure is known, including
  ! the mapping between reduced index and basis set pairs.
  ! The reduced set is divided into suitable batches.
  ! First vector is JSTART. Nr of vectors in r.s. is NVECS_RED.

  ! Determine batch length for this reduced set.
  ! Make sure to use the same formula as in the creation of disk
  ! address tables, etc, above:
  NBATCH = 1+(NVECS_RED-1)/MXNVC

  ! Loop over IBATCH
  JV1 = JSTART
  do IBATCH=1,NBATCH
    !write(u6,*) 'ibatch,nbatch = ',ibatch,nbatch
    IBATCH_TOT = IBATCH_TOT+1

    JNUM = NVLOC_CHOBATCH(IBATCH_TOT)

    ! Read the AO Cholesky vectors in the squared form (mu nu|iVec)
    JREDC = JRED
    NVRD = 0
    do while (NVRD < JNUM)
      call CHO_VECRD(ChoRed,size(ChoRed),JV1+NVRD,JV1+JNUM-1,iSym,NUMV,JREDC,MUSED)
      j = 1
      do i=1,nSym
        ipChoV(i) = j+NBAS(i)*NBAS(Mul(iSym,i))*NVRD
        j = j+NBAS(i)*NBAS(Mul(iSym,i))*JNUM
      end do
      if (NVRD == 0) CHSPC(1:j-1) = Zero
      call Cho_ReOrdr(IRC,ChoRed,size(ChoRed),1,JV1+NVRD,NUMV,NUMV,iSym,JREDC,2,ipChoV,CHSPC,iSkip)
      NVRD = NVRD+NUMV
    end do

    do iVec=1,JNUM
      jVec = JV1+iVec-1
      V1(ipV1+jVec-1) = DDot_(nBasI**2,DPT2AO,1,CHSPC(1+nBasI**2*(iVec-1)),1)
      V2(ipV2+jVec-1) = DDot_(nBasI**2,SSDM,1,CHSPC(1+nBasI**2*(iVec-1)),1)
      call DGemm_('N','N',nBasI,nAshT,nBasI,One,CHSPC(1+nBasI**2*(iVec-1)),nBasI,VecS,nBasI,Zero,ChoHalf(1,jVec),nBasI)
      call DGemm_('N','N',nBasI,nAshT,nBasI,One,DPT2AO,nBasI,ChoHalf(1,jVec),nBasI,Zero,DChoHalf(1,jVec),nBasI)
      do i=1,nAshT
        call DScal_(nBasI,EigS(i),DChoHalf(1+nBasI*(i-1),jVec),1)
      end do
    end do

    !! Read, add, and save the B_PT2 contribution
    do iVec=1,JNUM
      read(LuGAMMA,rec=JV1+iVec-1) WRK(1:nBasT**2)
      !! The contributions are doubled,
      !! because halved in PGet1_RI3?
      !! Coulomb
      WRK(1:nBasT**2) = WRK(1:nBasT**2)+V2(ipV2+JV1+iVec-2)*DPT2AO(1:nBasT**2)+V1(ipV1+JV1+iVec-2)*SSDM(1:nBasT**2)
      !! Exchange: B_SSDM(mu,nu,P) = D_{mu rho}*(rho sigma|P)*SSDM_{sigma nu}
      call DGemm_('N','T',nBasI,nBasI,nAshT,-One,DChoHalf(1,JV1+iVec-1),nBasI,VecS,nBasI,One,WRK,nBasI)
      write(LuGAMMA,rec=JV1+iVec-1) WRK(1:nBasT**2)
    end do
    JV1 = JV1+JNUM
  end do
end do
call mma_deallocate(ChoRed)

!! Exchange part of A_PT2
#ifdef _MOLCAS_MPP_
if (is_real_par()) then
  !! DChoHalf of all the ranks is collected in chunks of vectors and contracted with the local ChoHalf.
  A_PT2(:) = A_PT2/real(NPROCS,kind=wp)
  nVecT = NumCho_PT2(iSym)
  call GAIGOP_SCAL(nVecT,'+')
  call mma_MaxDBLE(MaxMem)
  nChunk = max(1,min(nVecT,MaxMem/(2*nBasI*nAshT)))
  call GAIGOP_SCAL(nChunk,'min')
  call mma_allocate(Buffer,nBasI*nAshT,nChunk,Label='Buffer')
  JVG = MAP2(myRank+1)
  do KV1=1,nVecT,nChunk
    KNUM = min(nChunk,nVecT-KV1+1)
    KV2 = KV1+KNUM-1
    Buffer(:,1:KNUM) = Zero
    do jVec=max(KV1-JVG+1,1),min(KV2-JVG+1,NumCho_PT2(iSym))
      Buffer(:,JVG+jVec-KV1) = DChoHalf(:,jVec)
    end do
    call GADGOP(Buffer,nBasI*nAshT*KNUM,'+')
    call DGEMM_('T','N',KNUM,NumCho_PT2(iSym),nBasI*nAshT,-One,Buffer,nBasI*nAshT,ChoHalf,nBasI*nAshT, &
                One,A_PT2(KV1+MaxVec_PT2*(JVG-1)),MaxVec_PT2)
  end do
  call mma_deallocate(Buffer)
  call GADGOP(A_PT2,MaxVec_PT2**2,'+')

  call GADGOP(V1,MaxVec_PT2,'+')
  call GADGOP(V2,MaxVec_PT2,'+')
  call mma_deallocate(MAP2)
else
#endif
  call DGEMM_('T','N',NumCho_PT2(iSym),NumCho_PT2(iSym),nBasI*nAshT,-One,DChoHalf,nBasI*nAshT,ChoHalf,nBasI*nAshT, &
              One,A_PT2,MaxVec_PT2)
#ifdef _MOLCAS_MPP_
end if
#endif

!! Coulomb for A_PT2
!! Consider using DGER?
call DGEMM_('N','T',MaxVec_PT2,MaxVec_PT2,1,Two,V1,MaxVec_PT2,V2,MaxVec_PT2,One,A_PT2,MaxVec_PT2)

! write to A_PT2 in LUAPT2
id = 0
call ddafile(LUAPT2,1,A_PT2,MaxVec_PT2**2,id)

!! close B_PT2
close(LuGAMMA)

call mma_deallocate(A_PT2)

call mma_deallocate(CHSPC)
call mma_deallocate(WRK)
call mma_deallocate(V1)
call mma_deallocate(V2)
call mma_deallocate(EigS)
call mma_deallocate(VecS)
call mma_deallocate(ChoHalf)
call mma_deallocate(DChoHalf)

end subroutine CnstAB_SSDM
