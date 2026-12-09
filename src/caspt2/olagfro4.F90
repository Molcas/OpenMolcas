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
! Copyright (C) 2021, Yoshio Nishimoto                                 *
!***********************************************************************

subroutine OLagFro4(NBSQT,iSym0,iSymI,iSymJ,iSymK,iSymL0,nDens,DAO,FMO,nCol,CMO)

use Index_Functions, only: nTri_Elem
use Symmetry_Info, only: Mul
use CHOVEC_IO, only: NVLOC_CHOBATCH
use Cholesky, only: InfVec, nnBstR
use ChoCASPT2, only: MXNVC, NUMCHO_PT2
#ifdef _MOLCAS_MPP_
use Para_Info, only: Is_Real_Par, King
#endif
use caspt2_module, only: NBAS, NBTCH, NBTCHES, NDEL, NSYM
use BLAS_wrappers, only: daxpy_, ddot_, dgemm_
use stdalloc, only: mma_allocate, mma_deallocate, mma_MaxDBLE
use Constants, only: Zero, One, Half
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: NBSQT, iSym0, iSymI, iSymJ, iSymK, iSymL0, nDens, nCol
real(kind=wp), intent(inout) :: DAO(NBSQT,nDens)
real(kind=wp), intent(out) :: FMO(NBSQT,nDens)
real(kind=wp), intent(in) :: CMO(NBSQT)
integer(kind=iwp) :: i, IBATCH, IBATCH_TOT, iDens, ILOC, ipChoV(8), ipVec, IRC, iSkip(8), iSMax, iSym, iSymIJ, iSymL, iVec, j, &
                     JNUM, JRED, JRED1, JRED2, JREDC, JSTART, JV1, MaxMem, MUSED, nBasI, nBasIJ, nBasJ, nBasK, nBasKL, nBasL, &
                     NBATCH, nOrbI, NSQV, NUMV, NVECS_RED, NVMX, NVRD, NVSUB
real(kind=wp) :: Scal, tmp
logical(kind=iwp) :: MOtrf
real(kind=wp), allocatable :: ChoHalf(:,:), ChoRed(:), CHSPC(:), DChoHalf(:,:), FAO(:,:), WRK1(:)

!! FMO is the Fock matrix in MO of each density, where only the columns 1:nCol are computed and the others are zero
FMO(:,:) = Zero

#ifdef _MOLCAS_MPP_
if (Is_Real_Par()) then
  !! To broadcast multiple DAOs
  if (.not. King()) DAO(:,:) = Zero
  call GADGOP(DAO,NBSQT*nDens,'+')
end if
#endif

iSym = iSym0
iSkip(1:nSym) = 1

nBasI = nBas(iSymI)
nBasJ = nBas(iSymJ)
iSymIJ = Mul(iSymI,iSymJ)
nBasIJ = nBasI*nBasJ
if (iSymI == iSymJ) nBasIJ = nTri_Elem(nBasI)
if (nBasIJ == 0) return

nBasK = nBas(iSymK)
iSMax = iSymK
if (iSymK == iSymI) iSMax = iSymJ
iSymL = Mul(iSymIJ,iSymK)
if (iSymL > iSMax) return !! should not
nBasL = nBas(iSymL0)
nBasKL = nBasK*nBasL
if (iSymK == iSymL0) nBasKL = nTri_Elem(nBasK)
if (nBasKL == 0) return

!! Either G = F[D]*C(:,1:nCol) (AO x MO) or the whole F[D] (AO) is computed, whichever needs fewer operations
nOrbI = nBasI-nDel(iSymI)
MOtrf = real(2+4*nDens,kind=wp)*real(nCol,kind=wp) < real(4*nDens,kind=wp)*real(nBasI,kind=wp)
if (MOtrf) then
  call mma_allocate(FAO,nBasI*nCol,nDens,Label='FAO')
  do iDens=1,nDens
    do i=1,nBasI
      do j=1,i-1
        tmp = (DAO(i+nBasI*(j-1),iDens)+DAO(j+nBasI*(i-1),iDens))*Half
        DAO(i+nBasI*(j-1),iDens) = tmp
        DAO(j+nBasI*(i-1),iDens) = tmp
      end do
    end do
  end do
  call mma_allocate(ChoHalf,nBasI,nCol,Label='ChoHalf')
  call mma_allocate(DChoHalf,nBasI,nCol,Label='DChoHalf')
else
  call mma_allocate(FAO,nBasI**2,nDens,Label='FAO')
  call mma_allocate(WRK1,nBasI**2,Label='WRK1')
end if
FAO(:,:) = Zero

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

IBATCH_TOT = NBTCHES(iSym)

JRED1 = 1
JRED2 = 0
if (NumCho_PT2(iSym) > 0) then
  JRED1 = InfVec(1,2,iSym)
  JRED2 = InfVec(NumCho_PT2(iSym),2,iSym)
end if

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

      ! ----- Fock-like transformations -----

      do iVec=1,NUMV
        ipVec = 1+nBasI**2*(iVec-1)
        if (MOtrf) then
          !! ChoHalf = L*C, G = (D.L)*ChoHalf-1/2*L*(D*ChoHalf)
          call DGEMM_('N','N',nBasI,nCol,nBasI,One,CHSPC(ipVec),nBasI,CMO,nBasI,Zero,ChoHalf,nBasI)
          do iDens=1,nDens
            Scal = DDot_(nBasI**2,DAO(1,iDens),1,CHSPC(ipVec),1)
            call DAXPY_(nBasI*nCol,Scal,ChoHalf,1,FAO(1,iDens),1)
            call DGEMM_('N','N',nBasI,nCol,nBasI,One,DAO(1,iDens),nBasI,ChoHalf,nBasI,Zero,DChoHalf,nBasI)
            call DGEMM_('N','N',nBasI,nCol,nBasI,-Half,CHSPC(ipVec),nBasI,DChoHalf,nBasI,One,FAO(1,iDens),nBasI)
          end do
        else
          do iDens=1,nDens
            call FDGTRF_RI(CHSPC(ipVec),DAO(:,iDens),FAO(:,iDens))
          end do
        end if
      end do
      NVRD = NVRD+NUMV
    end do
    JV1 = JV1+JNUM
  end do
end do

call mma_deallocate(CHSPC)
call mma_deallocate(ChoRed)
if (.not. MOtrf) then
  !! Have to symmetrize Fock-transformed matrices
  do iDens=1,nDens
    do i=1,nBasI
      do j=1,i-1
        tmp = (FAO(i+nBasI*(j-1),iDens)+FAO(j+nBasI*(i-1),iDens))*Half
        FAO(i+nBasI*(j-1),iDens) = tmp
        FAO(j+nBasI*(i-1),iDens) = tmp
      end do
    end do
  end do
end if

#ifdef _MOLCAS_MPP_
if (Is_Real_Par()) call GADGOP(FAO,size(FAO,kind=iwp),'+')
#endif

!! AO -> MO transformation
if (MOtrf) then
  call mma_deallocate(ChoHalf)
  call mma_deallocate(DChoHalf)
  do iDens=1,nDens
    call DGEMM_('T','N',nOrbI,nCol,nBasI,One,CMO,nBasI,FAO(1,iDens),nBasI,Zero,FMO(1,iDens),nOrbI)
  end do
else
  do iDens=1,nDens
    call OLagTrf(2,iSym,NBSQT,CMO,FMO(:,iDens),FAO(:,iDens),WRK1)
    FMO(nOrbI*nCol+1:,iDens) = Zero
  end do
  call mma_deallocate(WRK1)
end if
call mma_deallocate(FAO)

contains

subroutine FDGTRF_RI(ChoVec,DD,FF)

  real(kind=wp), intent(in) :: ChoVec(nBasI**2), DD(nBasI**2)
  real(kind=wp), intent(inout) :: FF(nBasI**2)
  real(kind=wp) :: Scal

  !! Coulomb
  Scal = DDot_(nBasI**2,DD,1,ChoVec,1)
  FF(1:nBasI**2) = FF(1:nBasI**2)+Scal*ChoVec(1:nBasI**2)

  !! Exchange
  call DGEMM_('T','N',nBasI,nBasI,nBasI,One,ChoVec,nBasI,DD,nBasI,Zero,WRK1,nBasI)
  call DGEMM_('T','T',nBasI,nBasI,nBasI,-Half,ChoVec,nBasI,WRK1,nBasI,One,FF,nBasI)

end subroutine FDGTRF_RI

end subroutine OLagFro4
