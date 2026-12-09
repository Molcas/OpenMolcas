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
use ChoCASPT2, only: MaxVec_PT2, MXNVC, NumCho_PT2
use caspt2_global, only: LuAPT2, LuGAMMA
use caspt2_module, only: NASHT, NBAS, NBAST, NBTCH, NBTCHES, NSYM
#ifdef _MOLCAS_MPP_
use Para_Info, only: Is_Real_Par, King, myRank, nProcs
#endif
use BLAS_wrappers, only: dcopy_, ddot_, dgemm_, dscal_
use LAPACK_wrappers, only: dsyev_
use stdalloc, only: mma_allocate, mma_deallocate, mma_MaxDBLE
use Constants, only: Zero, One, Two
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: NBSQT
real(kind=wp), intent(in) :: DPT2AO(NBSQT), SSDM(NBSQT)
integer(kind=iwp) :: i, IBATCH, IBATCH_TOT, id, iHi, iLo, ILOC, INFO, iost, ipChoV(8), ipV1, ipV2, IRC, iSkip(8), iSym, iVec, &
                     iVecSTA, j, JNUM, JRED, JRED1, JRED2, JREDC, JSTART, JV1, jVec, lRealName, MaxMem, MUSED, nBasI, NBATCH, &
                     nScr, NSQV, NUMV, NVCHUNK, NVCMAX, NVECS_RED, nVecT, NVMX, NVRD, NVSUB
real(kind=wp) :: Dum(1)
logical(kind=iwp) :: is_error
character(len=4096) :: RealName
real(kind=wp), allocatable :: A_PT2(:), Buffer(:,:), ChoHalf(:,:), ChoRed(:), CHSPC(:), DChoVec(:), Eig(:), EigS(:), Scr(:), &
                              V1(:), V2(:), Vec(:,:), VecS(:,:), WRK(:)
integer(kind=iwp), external :: isFreeUnit
#ifdef _MOLCAS_MPP_
integer(kind=iwp), allocatable :: map2(:)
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

call mma_allocate(WRK,nBasT**2,Label='WRK')
!! V(P) = (mu nu|P)*D_{mu nu}
call mma_allocate(V1,MaxVec_PT2,Label='V1')
call mma_allocate(V2,MaxVec_PT2,Label='V2')
V1(:) = Zero
V2(:) = Zero

!! SSDM is spanned by the active orbitals, so that it has at most nAshT non-zero eigenvalues.
!! SSDM = VecS*EigS*VecS^T
call mma_allocate(Vec,nBasI,nBasI,Label='Vec')
call mma_allocate(Eig,nBasI,Label='Eig')
call DCopy_(nBasI**2,SSDM,1,Vec,1)
call dsyev_('V','U',nBasI,Vec,nBasI,Eig,Dum,-1,INFO)
nScr = int(Dum(1),kind=iwp)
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

! ChoHalf(mu a,P) = (mu nu|P)*VecS(nu,a), DChoVec(mu a) = D_{mu rho}*ChoHalf(rho a,P)*EigS(a)
call mma_allocate(ChoHalf,nBasI*nAshT,NumCho_PT2(iSym),Label='ChoHalf')
call mma_allocate(DChoVec,nBasI*nAshT,Label='DChoVec')

! the most vectors in one batch
NVMX = maxval(NVLOC_CHOBATCH(NBTCHES(iSym)+1:NBTCHES(iSym)+NBTCH(iSym)))
call mma_MaxDBLE(MaxMem)
NSQV = 0
do i=1,nSym
  NSQV = NSQV+NBAS(i)*NBAS(Mul(iSym,i))
end do
NVSUB = max(1,min(NVMX,int(0.9_wp*real(MaxMem,kind=wp),kind=iwp)/(NSQV+nnBstR(iSym,1))))
call mma_allocate(CHSPC,NSQV*NVSUB,Label='CHSPC')
call mma_allocate(ChoRed,nnBstR(iSym,1)*NVSUB,Label='ChoRed')

JRED1 = 1
JRED2 = 0
if (NumCho_PT2(iSym) > 0) then
  JRED1 = InfVec(1,2,iSym)
  JRED2 = InfVec(NumCho_PT2(iSym),2,iSym)
end if

#ifdef _MOLCAS_MPP_
if (is_real_par()) then
  call mma_allocate(MAP2,nProcs,Label='MAP2')
  MAP2(:) = 0
  MAP2(myRank+1) = sum(NumCho_PT2(1:nSym)) ! MJRED2-JRED1+1
  call GAIGOP(MAP2,NPROCS,'+')
  nVecT = sum(MAP2)

  do i=nprocs,2,-1
    map2(i) = sum(map2(1:i-1))+1
  end do
  map2(1) = 1
  ipV1 = map2(myRank+1)
  ipV2 = map2(myRank+1)
  call mma_deallocate(MAP2)
  A_PT2(:) = A_PT2(:)/real(NPROCS,kind=wp)
else
#endif
  nVecT = NumCho_PT2(iSym)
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
      call CHO_VECRD(ChoRed,size(ChoRed,kind=iwp),JV1+NVRD,JV1+min(NVRD+NVSUB,JNUM)-1,iSym,NUMV,JREDC,MUSED)
      j = 1
      do i=1,nSym
        ipChoV(i) = j
        j = j+NBAS(i)*NBAS(Mul(iSym,i))*NUMV
      end do
      CHSPC(1:j-1) = Zero
      call Cho_ReOrdr(IRC,ChoRed,size(ChoRed,kind=iwp),1,JV1+NVRD,NUMV,NUMV,iSym,JREDC,2,ipChoV,CHSPC,iSkip)

      do iVec=1,NUMV
        jVec = JV1+NVRD+iVec-1
        V1(ipV1+jVec-1) = DDot_(nBasI**2,DPT2AO,1,CHSPC(1+nBasI**2*(iVec-1)),1)
        V2(ipV2+jVec-1) = DDot_(nBasI**2,SSDM,1,CHSPC(1+nBasI**2*(iVec-1)),1)
        call DGemm_('N','N',nBasI,nAshT,nBasI,One,CHSPC(1+nBasI**2*(iVec-1)),nBasI,VecS,nBasI,Zero,ChoHalf(1,jVec),nBasI)
        call DGemm_('N','N',nBasI,nAshT,nBasI,One,DPT2AO,nBasI,ChoHalf(1,jVec),nBasI,Zero,DChoVec,nBasI)
        do i=1,nAshT
          call DScal_(nBasI,EigS(i),DChoVec(1+nBasI*(i-1)),1)
        end do
        !! Read, add, and save the B_PT2 contribution
        read(LuGAMMA,rec=jVec) WRK(1:nBasT**2)
        !! The contributions are doubled,
        !! because halved in PGet1_RI3?
        !! Coulomb
        WRK(1:nBasT**2) = WRK(1:nBasT**2)+V2(ipV2+jVec-1)*DPT2AO(1:nBasT**2)+V1(ipV1+jVec-1)*SSDM(1:nBasT**2)
        !! Exchange: B_SSDM(mu,nu,P) = D_{mu rho}*(rho sigma|P)*SSDM_{sigma nu}
        call DGemm_('N','T',nBasI,nBasI,nAshT,-One,DChoVec,nBasI,VecS,nBasI,One,WRK,nBasI)
        write(LuGAMMA,rec=jVec) WRK(1:nBasT**2)
      end do
      NVRD = NVRD+NUMV
    end do
    JV1 = JV1+JNUM
  end do
end do
call mma_deallocate(ChoRed)
call mma_deallocate(CHSPC)
call mma_deallocate(DChoVec)

!! Exchange part of A_PT2
call mma_MaxDBLE(MaxMem)
NVCMAX = max(1,min(nVecT,MaxMem/(2*nBasI*nAshT)))
#ifdef _MOLCAS_MPP_
if (is_real_par()) call GAIGOP_SCAL(NVCMAX,'min')
#endif
call mma_allocate(Buffer,nBasI*nAshT,NVCMAX,Label='Buffer')
do iVecSTA=0,nVecT-1,NVCMAX
  NVCHUNK = min(NVCMAX,nVecT-iVecSTA)
  Buffer(:,1:NVCHUNK) = Zero
  do jVec=max(iVecSTA-ipV1+2,1),min(iVecSTA+NVCHUNK-ipV1+1,NumCho_PT2(iSym))
    call DGemm_('N','N',nBasI,nAshT,nBasI,One,DPT2AO,nBasI,ChoHalf(1,jVec),nBasI,Zero,Buffer(1,ipV1+jVec-iVecSTA-1),nBasI)
    do i=1,nAshT
      call DScal_(nBasI,EigS(i),Buffer(1+nBasI*(i-1),ipV1+jVec-iVecSTA-1),1)
    end do
  end do
# ifdef _MOLCAS_MPP_
  if (is_real_par()) call GADGOP(Buffer,nBasI*nAshT*NVCHUNK,'+')
# endif
  if (NumCho_PT2(iSym) > 0) &
    call DGEMM_('T','N',NVCHUNK,NumCho_PT2(iSym),nBasI*nAshT,-One,Buffer,nBasI*nAshT,ChoHalf,nBasI*nAshT, &
                One,A_PT2(iVecSTA+1+MaxVec_PT2*(ipV1-1)),MaxVec_PT2)
end do
call mma_deallocate(Buffer)
#ifdef _MOLCAS_MPP_
if (is_real_par()) then
  call GADGOP(A_PT2,MaxVec_PT2**2,'+')
  call GADGOP(V1,MaxVec_PT2,'+')
  call GADGOP(V2,MaxVec_PT2,'+')
end if
#endif

! Coulomb for A_PT2
call DGEMM_('N','T',MaxVec_PT2,MaxVec_PT2,1,Two,V1,MaxVec_PT2,V2,MaxVec_PT2,One,A_PT2,MaxVec_PT2)

! write to A_PT2 in LUAPT2
id = 0
call ddafile(LUAPT2,1,A_PT2,MaxVec_PT2**2,id)

!! close B_PT2
close(LuGAMMA)

call mma_deallocate(A_PT2)

call mma_deallocate(WRK)
call mma_deallocate(V1)
call mma_deallocate(V2)
call mma_deallocate(EigS)
call mma_deallocate(VecS)
call mma_deallocate(ChoHalf)

end subroutine CnstAB_SSDM
