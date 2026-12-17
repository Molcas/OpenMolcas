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

subroutine VVVOX2(KEEP,iSym,iSymI,iSymJ,iSymK,iSymL,nBasT,vLag,CMO,WRK,DPT2AO,DPT2CAO,FPT2AO,FPT2CAO,FIFA,FIMO)

use Index_Functions, only: nTri_Elem
use Symmetry_Info, only: Mul
use ChoVec_io, only: NVLOC_CHOBATCH
use Cholesky_Vectors, only: Get_Cholesky_VectorsD
use Cholesky, only: InfVec, nnBstR
use caspt2_global, only: LuGAMMA
use ChoCASPT2, only: MXNVC, NCHSPC, numcho_pt2
use Orbital_Spaces, only: nAsh
use caspt2_module, only: IFMSCOUP, iRlxRoot, JSTATE, NBAS, NBTCH, NBTCHES, NDELT, NFROT, NISH, NSSH, NSYM
use BLAS_wrappers, only: ddot_, dgemm_
use stdalloc, only: mma_allocate, mma_deallocate, mma_MaxDBLE
use Constants, only: Zero, One, Two, Half
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: KEEP(8), iSym, iSymI, iSymJ, iSymK, iSymL, nBasT
real(kind=wp), intent(inout) :: vLag(nBasT,nBasT), WRK(nBasT,nBasT), FPT2AO(nBasT**2), FPT2CAO(nBasT**2), FIFA(nBasT**2), &
                                FIMO(nBasT**2)
real(kind=wp), intent(in) :: CMO(nBasT,nBasT), DPT2AO(nBasT**2), DPT2CAO(nBasT**2)
integer(kind=iwp) :: i, IBATCH, IBATCH_TOT, ILOC, ipChoV(8), IRC, iSkip(8), iSMax, ISTLT(8), ISTSQ(8), iSymIJ, iSymL_, iVec, j, &
                     JNUM, JRED, JRED1, JRED2, JREDC, JSTART, jSym, JV1, KEEPI, KEEPJ, KEEPK, KEEPL, MaxMem, MUSED, nAshI, nB, &
                     nB2, nB3, nBasI, nBasIJ, nBasJ, nBasK, nBasKL, nBasL, NBATCH, nIshI, nOcc, nOrbI, nRow, nSshI, NUMV, &
                     NVECS_RED, NVMX, NVRD
real(kind=wp) :: tmp
logical(kind=iwp) :: NewPath
real(kind=wp), allocatable :: ChoHalf(:), ChoRed(:), CHSPC(:), GVirOcc(:,:,:), HTSPC(:), HTVec(:)

iSkip(1:nSym) = 1

ISTSQ(1) = 0
ISTLT(1) = 0
do jSym=2,nSym
  nB = nBas(jSym-1)
  nB2 = nB**2
  nB3 = nTri_Elem(nB2)
  ISTSQ(jSym) = ISTSQ(jSym-1)+nB2
  ISTLT(jSym) = ISTLT(jSym-1)+nB3
end do

nBasI = nBas(iSymI)
KEEPI = KEEP(iSymI)
!nAuxI = nAux(iSymI)
nBasJ = nBas(iSymJ)
KEEPJ = KEEP(iSymJ)
!nAuxJ = nAux(iSymJ)
iSymIJ = Mul(iSymI,iSymJ)
nBasIJ = nBasI*nBasJ
if (iSymI == iSymJ) nBasIJ = nTri_Elem(nBasI)
if (nBasIJ == 0) return

nBasK = nBas(iSymK)
KEEPK = KEEP(iSymK)
!nAuxK = nAux(iSymK)
iSMax = iSymK
if (iSymK == iSymI) iSMax = iSymJ
iSymL_ = Mul(iSymIJ,iSymK)
if (iSymL_ > iSMax) return !! should not
nBasL = nBas(iSymL_)
KEEPL = KEEP(iSymL_)
!nAuxL = nAux(iSymL_)
nBasKL = nBasK*nBasL
if (iSymK == iSymL) nBasKL = nTri_Elem(nBasK)
if (nBasKL == 0) return

! INTEGRAL BLOCK EXCLUDED BY SETTING KEEP PARAMETERS?
if (KEEPI+KEEPJ+KEEPK+KEEPL /= 0) return
!! This will not work when the number of the inactive orbital is 0
!if (nAuxI+nAuxJ+nAuxK+nAuxL == 0) return ! frozen orbitals

jSym = iSymJ
!kSym = iSymK
!lSym = iSymL
nIshI = nIsh(iSym)
!nIshJ = nIsh(jSym)
!nIshK = nIsh(kSym)
!nIshL = nIsh(lSym)
nAshI = nAsh(iSym)
!nAshJ = nAsh(jSym)
!nAshK = nAsh(kSym)
!nAshL = nAsh(lSym)
nSshI = nSsh(iSym)
!nSshJ = nSsh(jSym)
!nSshK = nSsh(kSym)
!nSshL = nSsh(lSym)
nOcc = nIshI+nAshI
nOrbI = nOcc+nSshI

! With few occupied orbitals, use the virtual rows of HTSPC as GVirOcc*C_occ^T in (3) and (4)
! Otherwise, the conventional algorithm should be more efficient
NewPath = (nOcc > 0) .and. (real(nOcc,kind=wp)*(Two*nBasI+nSshI) < real(nOrbI,kind=wp)*nBasI)
nRow = nOrbI
if (NewPath) nRow = nOcc

if (NUMCHO_PT2(iSym) == 0) return

! the most vectors in one batch
NVMX = maxval(NVLOC_CHOBATCH(NBTCHES(iSym)+1:NBTCHES(iSym)+NBTCH(iSym)))
call mma_allocate(CHSPC,NCHSPC,Label='CHSPC')
if (NewPath) then
  call mma_allocate(HTSPC,nOcc*nBasI*NVMX,Label='HISPC')
  call mma_allocate(GVirOcc,nSshI,nOcc,NVMX,Label='GVirOcc')
  call mma_allocate(ChoHalf,nBasI*nOcc*NVMX,Label='ChoHalf')
else
  call mma_allocate(HTSPC,NCHSPC,Label='HISPC')
end if
call mma_allocate(HTVec,nBasT**2,Label='HTVEC')
! For the reduced vectors: use up to 90% of the free memory
call mma_MaxDBLE(MaxMem)
call mma_allocate(ChoRed,max(min(nnBstR(iSym,1)*NVMX,int(0.9_wp*MaxMem,kind=iwp)),nnBstR(iSym,1)),Label='ChoRed')

IBATCH_TOT = NBTCHES(iSym)

JRED1 = InfVec(1,2,jSym)
JRED2 = InfVec(NumCho_PT2(jSym),2,jSym)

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
  !JEND = JSTART+NVECS_RED-1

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

    ! ----- Construct orbital Lagrangian -----

    !! CHSPC       :: (mu nu|P)
    !! HTSPC       :: ( q nu|P) (only the occupied q if NewPath)
    !! GVirOcc     :: ( s  o|P) (SI and SA blocks, only if NewPath)
    !! Bra and Ket :: (ia|P) = T_{ij}^{ab}*(jb|P)
    !! In 1), HT_{i mu,P} = C_{mu a}*(ia|P)
    !!        (ia|P) read from disk
    !! In 3), L_{i mu} = HT_{i nu,P} * (mu nu|P)
    !! Then, L_{pi} = C_{mu p} * L_{i mu}^T
    !! Transpose is done in VVVO_Drv2,
    !! and C_{mu p} is in OLagVVVO

    !! 1) Half back-transformation of Bra and Ket density
    !! Read the 3c-2e pseudo-density (in MO), and half transform
    call VVVOTRA_RI(CMO,CHSPC,size(CHSPC,kind=iwp),HTSPC,JNUM,IBATCH_TOT,IBATCH_TOT,nRow)

    !! 2) read the AO Cholesky vectors in the squared form (mu nu|iVec)
    JREDC = JRED
    NVRD = 0
    do while (NVRD < JNUM)
      call CHO_VECRD(ChoRed,size(ChoRed,kind=iwp),JV1+NVRD,JV1+JNUM-1,iSym,NUMV,JREDC,MUSED)
      j = 1
      do i=1,nSym
        ipChoV(i) = j+NBAS(i)*NBAS(Mul(iSym,i))*NVRD
        j = j+NBAS(i)*NBAS(Mul(iSym,i))*JNUM
      end do
      if (NVRD == 0) CHSPC(1:j-1) = Zero
      call Cho_ReOrdr(IRC,ChoRed,size(ChoRed,kind=iwp),1,JV1+NVRD,NUMV,NUMV,iSym,JREDC,2,ipChoV,CHSPC,iSkip)
      NVRD = NVRD+NUMV
    end do

    ! ----- Fock-like transformations (if needed) -----

    if ((nFroT == 0) .and. (nDelT == 0)) then
      do iVec=1,JNUM
        call FDGTRF(CHSPC(1+nBasT**2*(iVec-1):),DPT2AO,FPT2AO)
        call FDGTRF(CHSPC(1+nBasT**2*(iVec-1):),DPT2CAO,FPT2CAO)
      end do
    end if

    !! 3) Contract with Cholesky vectors
    call DGemm_('N','T',nRow,nBasI,nBasI*JNUM,Two,HTSPC,nRow,CHSPC,nBasI,One,vLag,nBasI)
    if (NewPath) then
      !! virtual rows: W(mu,o,P) = (mu nu|P) C(nu,o), then vLag(s,mu) += 2 G(s,o,P) W(mu,o,P)
      do iVec=1,JNUM
        call DGemm_('N','N',nBasI,nOcc,nBasI,One,CHSPC(1+nBasI**2*(iVec-1):),nBasI,CMO(1,1),nBasI, &
                    Zero,ChoHalf(1+nBasI*nOcc*(iVec-1)),nBasI)
      end do
      call DGemm_('N','T',nSshI,nBasI,nOcc*JNUM,Two,GVirOcc,nSshI,ChoHalf,nBasI,One,vLag(1+nOcc,1),nBasI)
    end if

    !! 4) Construct the 3c-2e pseudo-density in AO
    !! D_{p nu} -> D_{mu nu}
    !! i.e., construct B_PT2, used in ALASKA
    call DGemm_('N','N',nBasI,nBasI*JNUM,nRow,One,CMO(1,1),nBasI,HTSPC,nRow,Zero,CHSPC,nBasI)
    if (NewPath) then
      !! virtual rows: Z(mu,o,P) = C(mu,s) G(s,o,P), then B(mu,nu,P) += Z(mu,o,P) C(nu,o)
      call DGemm_('N','N',nBasI,nOcc*JNUM,nSshI,One,CMO(1,1+nOcc),nBasI,GVirOcc,nSshI,Zero,ChoHalf,nBasI)
      do iVec=1,JNUM
        call DGemm_('N','T',nBasI,nBasI,nOcc,One,ChoHalf(1+nBasI*nOcc*(iVec-1)),nBasI,CMO(1,1),nBasI, &
                    One,CHSPC(1+nBasI**2*(iVec-1):),nBasI)
      end do
    end if

    !! 5) Save the 3c-2e pseudo-density in the disk
    !! it may be replaced with ddafile
    do iVec=1,JNUM
      if (IFMSCOUP .and. (jState /= 1)) then
        read(LuGamma,rec=iVec+JV1-1) HTVec(1:nBasI**2)
        HTVec(1:nBasI**2) = HTVec(1:nBasI**2)+CHSPC(nBasI**2*(iVec-1)+1:nBasI**2*iVec)
        write(LuGamma,rec=iVec+JV1-1) HTVec(1:nBasI**2)
      else if ((jState == iRlxRoot) .or. IFMSCOUP) then
        write(LuGamma,rec=iVec+JV1-1) CHSPC(1+nBasI**2*(iVec-1):nBasI**2*iVec)
      end if
    end do

    JV1 = JV1+JNUM
  end do
end do

call mma_deallocate(CHSPC)
call mma_deallocate(ChoRed)
call mma_deallocate(HTSPC)
call mma_deallocate(HTVec)
if (NewPath) then
  call mma_deallocate(GVirOcc)
  call mma_deallocate(ChoHalf)
end if

!! Have to (?) symmetrize Fock-transformed matrices
if ((nFroT == 0) .and. (nDelT == 0)) then
  do i=1,nBasI
    do j=1,i-1
      tmp = (FPT2AO(i+nBasI*(j-1))+FPT2AO(j+nBasI*(i-1)))*Half
      FPT2AO(i+nBasI*(j-1)) = Tmp
      FPT2AO(j+nBasI*(i-1)) = Tmp
      tmp = (FPT2CAO(i+nBasI*(j-1))+FPT2CAO(j+nBasI*(i-1)))*Half
      FPT2CAO(i+nBasI*(j-1)) = Tmp
      FPT2CAO(j+nBasI*(i-1)) = Tmp
      if (nFroT /= 0) then
        tmp = (FIFA(i+nBasI*(j-1))+FIFA(j+nBasI*(i-1)))*Half
        FIFA(i+nBasI*(j-1)) = Tmp
        FIFA(j+nBasI*(i-1)) = Tmp
        tmp = (FIMO(i+nBasI*(j-1))+FIMO(j+nBasI*(i-1)))*Half
        FIMO(i+nBasI*(j-1)) = Tmp
        FIMO(j+nBasI*(i-1)) = Tmp
      end if
    end do
  end do
end if

contains

subroutine FDGTRF(ChoVec,DD,FF)

  real(kind=wp), intent(in) :: ChoVec(nBasI**2), DD(nBasI**2)
  real(kind=wp), intent(inout) :: FF(nBasI**2)

  !! Coulomb
  FF(:) = FF(:)+DDot_(nBasI**2,DD,1,ChoVec,1)*ChoVec(:)

  !! Exchange
  call DGEMM_('T','N',nBasI,nBasI,nBasI,One,ChoVec,nBasI,DD,nBasI,Zero,WRK,nBasI)
  call DGEMM_('T','T',nBasI,nBasI,nBasI,-Half,ChoVec,nBasI,WRK,nBasI,One,FF,nBasI)

end subroutine FDGTRF

subroutine VVVOTRA_RI(CMO,CHSPC_,NCHSPC,HTSPC_,NVEC,IBSTA,IBEND,nRow)
  !! CHSPC is used as a temporary array

  integer(kind=iwp), intent(in) :: NCHSPC, NVEC, IBSTA, IBEND, nRow
  real(kind=wp), intent(in) :: CMO(nBasI,nOrbI)
  real(kind=wp), intent(inout) :: CHSPC_(NCHSPC), HTSPC_(nRow,nBasI,NVEC)
  integer(kind=iwp) :: IPQ, jVec, ldA, nBra
  integer(kind=iwp), parameter :: Inactive = 1, Active = 2, Virtual = 3

  ! leading dimension of the Cholesky blocks with active rows: at least 1, also without active orbitals
  ldA = max(1,nAshI)

  !! BraAI
  call Get_Cholesky_VectorsD(Inactive,Active,JSYM,CHSPC_,NCHSPC,nBra,IBSTA,IBEND)
  IPQ = nAshI*nIshI
  do jVec=1,NVEC
    ! a. AI -> mu I
    call DGemm_('T','T',nIshI,nBasI,nAshI,One,CHSPC_(1+IPQ*(jVec-1)),ldA,CMO(1,1+nIshI),nBasI,Zero,HTSPC_(1,1,jVec),nRow)
    ! a. AI -> A mu
    call DGemm_('N','T',nAshI,nBasI,nIshI,One,CHSPC_(1+IPQ*(jVec-1)),ldA,CMO(1,1),nBasI,Zero,HTSPC_(1+nIshI,1,jVec),nRow)
  end do

  ! the SI and SA blocks are empty without secondary orbitals (and their CMO and HTSPC_ columns/rows do not exist)
  if (nSshI > 0) then
    !! BraSI
    call Get_Cholesky_VectorsD(Inactive,Virtual,JSYM,CHSPC_,NCHSPC,nBra,IBSTA,IBEND)
    IPQ = nIshI*nSshI
    do jVec=1,NVEC
      ! b. SI -> mu I
      call DGemm_('T','T',nIshI,nBasI,nSshI,One,CHSPC_(1+IPQ*(jVec-1)),nSshI,CMO(1,1+nIshI+nAshI),nBasI,One,HTSPC_(1,1,jVec),nRow)
      ! a. SI -> S mu
      if (NewPath) then
        GVirOcc(:,1:nIshI,jVec) = reshape(CHSPC_(1+IPQ*(jVec-1):IPQ*jVec),[nSshI,nIshI])
      else
        call DGemm_('N','T',nSshI,nBasI,nIshI,One,CHSPC_(1+IPQ*(jVec-1)),nSshI,CMO(1,1),nBasI, &
                    Zero,HTSPC_(1+nIshI+nAshI,1,jVec),nRow)
      end if
    end do

    !! BraSA
    call Get_Cholesky_VectorsD(Active,Virtual,JSYM,CHSPC_,NCHSPC,nBra,IBSTA,IBEND)
    IPQ = nAshI*nSshI
    do jVec=1,NVEC
      ! d. SA -> mu A
      call DGemm_('T','T',nAshI,nBasI,nSshI,One,CHSPC_(1+IPQ*(jVec-1)),nSshI,CMO(1,1+nIshI+nAshI),nBasI, &
                  One,HTSPC_(1+nIshI,1,jVec),nRow)
      ! b. SA -> S mu
      if (NewPath) then
        GVirOcc(:,nIshI+1:nOcc,jVec) = reshape(CHSPC_(1+IPQ*(jVec-1):IPQ*jVec),[nSshI,nAshI])
      else
        call DGemm_('N','T',nSshI,nBasI,nAshI,One,CHSPC_(1+IPQ*(jVec-1)),nSshI,CMO(1,1+nIshI),nBasI, &
                    One,HTSPC_(1+nIshI+nAshI,1,jVec),nRow)
      end if
    end do
  end if

  !! BraAA
  call Get_Cholesky_VectorsD(Active,Active,JSYM,CHSPC_,NCHSPC,nBra,IBSTA,IBEND)
  IPQ = nAshI*nAshI
  do jVec=1,NVEC
    ! b. AA -> mu A
    call DGemm_('T','T',nAshI,nBasI,nAshI,One,CHSPC_(1+IPQ*(jVec-1)),ldA,CMO(1,1+nIshI),nBasI,One,HTSPC_(1+nIshI,1,jVec),nRow)
    ! c. AA -> A mu
    call DGemm_('N','T',nAshI,nBasI,nAshI,One,CHSPC_(1+IPQ*(jVec-1)),ldA,CMO(1,1+nIshI),nBasI,One,HTSPC_(1+nIshI,1,jVec),nRow)
  end do

end subroutine VVVOTRA_RI

end subroutine VVVOX2
