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

subroutine TRDNS2O(IVEC,JVEC,DPT2,MDPT2,NDPT2,SCAL,H0)
! Add to the block-off-diag parts of transition density matrix,
!    DPT2(p,q) = Add <IVEC| E(p,q) |JVEC>.
! i.e. inact/act, inact/virt and act/virt submatrices only,
! where IVEC, JVEC stands for the 1st-order perturbed CASPT2
! wave functions stored as vectors nr IVEC, JVEC on LUSOLV.
! H0 = .true. for the gradient (only the couplings of H0, see Cpl_Code),
! .false. for the expectation value (all couplings).
! With direct case H in chunks (single-state gradient, Schur_Solver) case H is formed again batch by batch, and its
! couplings are added after the other blocks (TRDNS2O_H).

#ifdef _MOLCAS_MPP_
use Para_Info, only: Is_Real_Par
#endif
use Case_Pairs, only: Cpl_Block, Cpl_N1, Cpl_Read_Vec, Cpl_Spec1
use EQSOLV, only: Cpl_Code, iCaseH1, iCaseH2
use fake_GA, only: GA_Arrays
use caspt2_global, only: LISTS
use Orbital_Spaces, only: nAsh
use caspt2_module, only: nASup, nIsh, nOrb, nSym
use Schur_Solver, only: DirectH_Chunks, DirectH_Grad, Schur_H_Chunk, Schur_H_Chunk_Vec, Schur_H_Get, Schur_H_Get_Begin, &
                        Schur_H_Get_Free, Schur_H_nBatch
use Vec_Backup, only: BackupVecs
use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Zero, One
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: IVEC, JVEC, MDPT2
real(kind=wp), intent(inout) :: DPT2(MDPT2)
integer(kind=iwp), intent(inout) :: NDPT2
real(kind=wp), intent(in) :: SCAL
logical(kind=iwp), intent(in) :: H0
integer(kind=iwp) :: iCase1, iCase2, iCaseHi, idoff, idpq, idqp, iLoop, ip, iq, iSta, iSym, iSym1, iSym2, lVec1, lVec2, na, nas1, &
                     nas2, ni, nis1, nis2, nLoop, no, nWec1
logical(kind=iwp) :: HChunks
real(kind=wp), allocatable :: SCR(:), VecKeepI(:), VecKeepJ(:), WEC1(:)

NDPT2 = sum(NORB(1:NSYM)**2)

! Case H in chunks: the loops below skip case H
HChunks = DirectH_Chunks .and. DirectH_Grad
iCaseHi = 13
if (HChunks) iCaseHi = iCaseH1-1

call BackupVecs(1,IVEC,VecKeepI)
if (IVEC /= JVEC) call BackupVecs(1,JVEC,VecKeepJ)

call PTRTOC(0,IVEC,IVEC)
if (IVEC /= JVEC) call PTRTOC(0,JVEC,JVEC)
NLOOP = 2
if (IVEC == JVEC) NLOOP = 1
do ILOOP=1,NLOOP

  do ICASE1=1,iCaseHi
    do ISYM1=1,NSYM
      if (.not. Cpl_Block(ICASE1,ISYM1,NAS1,NIS1)) cycle
      call Get_V1()
      do ICASE2=ICASE1+1,iCaseHi
        if (Cpl_Code(ICASE2,ICASE1,H0) == 0) cycle
        do ISYM2=1,NSYM
          if (.not. Cpl_Block(ICASE2,ISYM2,NAS2,NIS2)) cycle
          call RHS_ALLO(NAS2,NIS2,LVEC2)
          call Cpl_Read_Vec(NAS2,NIS2,LVEC2,ICASE2,ISYM2,IVEC,JVEC,(IVEC /= JVEC) .and. (ILOOP == 2),SCAL)
          call Off(1,NIS2)
          call RHS_FREE(LVEC2)
        end do
      end do
      call RHS_FREE(LVEC1)
      call mma_deallocate(WEC1)
    end do
  end do

end do
if (HChunks) call TRDNS2O_H()

call GADGOP(DPT2,NDPT2,'+')

if (IVEC /= JVEC) then
  call mma_allocate(SCR,NDPT2,Label='SCR')
  ISTA = 1
  do ISYM=1,NSYM
    NO = NORB(ISYM)
    call TRNSPS(NO,NO,DPT2(ISTA),SCR)
    DPT2(ISTA:ISTA+NO**2-1) = SCR(1:NO**2)
    ISTA = ISTA+NO**2
  end do
  call mma_deallocate(SCR)
end if

call PTRTOSR(1,IVEC,IVEC)
if (IVEC /= JVEC) call PTRTOSR(1,JVEC,JVEC)
call BackupVecs(2,IVEC,VecKeepI)
if (IVEC /= JVEC) call BackupVecs(2,JVEC,VecKeepJ)
if (IVEC == JVEC) then
  IDOFF = 0
  do ISYM=1,NSYM
    NI = NISH(ISYM)
    NA = NASH(ISYM)
    NO = NORB(ISYM)
    do IP=1,NI+NA
      do IQ=NI+1,NO
        IDPQ = IDOFF+IP+NO*(IQ-1)
        IDQP = IDOFF+IQ+NO*(IP-1)
        DPT2(IDQP) = DPT2(IDPQ)
      end do
    end do
    IDOFF = IDOFF+NO**2
  end do
end if

contains

subroutine Get_V1()
  ! The block (ICASE1,ISYM1) of the left vector of loop ILOOP in the standard representation (LVEC1) and its one-electron
  ! part (WEC1, NWEC1 elements; a dummy of one element if there is none).

# ifdef _MOLCAS_MPP_
  integer(kind=iwp) :: nVec1
  real(kind=wp), allocatable :: TMP1(:)
# endif
  integer(kind=iwp) :: iMltOp, lScr

  call RHS_ALLO(NAS1,NIS1,LVEC1)
  call RHS_SCAL(NAS1,NIS1,LVEC1,Zero)
  if (ICASE1 <= 11) then
    call RHS_ALLO(NAS1,NIS1,LSCR)
    call Cpl_Read_Vec(NAS1,NIS1,LSCR,ICASE1,ISYM1,IVEC,JVEC,(IVEC /= JVEC) .and. (ILOOP == 1),SCAL)
    call RHS_STRANS(NAS1,NIS1,One,LSCR,LVEC1,ICASE1,ISYM1)
    call RHS_FREE(LSCR)
  else
    call Cpl_Read_Vec(NAS1,NIS1,LVEC1,ICASE1,ISYM1,IVEC,JVEC,(IVEC /= JVEC) .and. (ILOOP == 1),SCAL)
  end if
  NWEC1 = Cpl_N1(ICASE1,ISYM1,NIS1)
  if (NWEC1 > 0) then
    call mma_allocate(WEC1,NWEC1,Label='WEC1')
    WEC1(:) = Zero
    IMLTOP = 1
#   ifdef _MOLCAS_MPP_
    if (IS_REAL_PAR()) then
      NVEC1 = NIS1*NAS1
      call mma_allocate(TMP1,NVEC1,Label='TMP1')
      call RHS_GET(NAS1,NIS1,LVEC1,TMP1)
      call Cpl_Spec1(IMLTOP,ICASE1,ISYM1,TMP1,NVEC1,WEC1,NWEC1)
      call mma_deallocate(TMP1)
    else
#   endif
      call Cpl_Spec1(IMLTOP,ICASE1,ISYM1,GA_Arrays(LVEC1)%A,size(GA_Arrays(LVEC1)%A,kind=iwp),WEC1,NWEC1)
#   ifdef _MOLCAS_MPP_
    end if
#   endif
  else
    NWEC1 = 1
    call mma_allocate(WEC1,NWEC1,Label='WEC1')
  end if

end subroutine Get_V1

subroutine Off(jLo,jHi)
  ! OFFDNS for the blocks (ICASE1,ISYM1) in LVEC1 and WEC1 and (ICASE2,ISYM2) in LVEC2, which holds the columns jLo..jHi
  ! of its block.

  integer(kind=iwp), intent(in) :: jLo, jHi
# ifdef _MOLCAS_MPP_
  integer(kind=iwp) :: nCol, nVec1, nVec2
  real(kind=wp), allocatable :: TMP1(:), TMP2(:)

  if (IS_REAL_PAR()) then
    nCol = jHi-jLo+1
    NVEC1 = NIS1*NAS1
    NVEC2 = nCol*NAS2
    call mma_allocate(TMP1,NVEC1,Label='TMP1')
    call mma_allocate(TMP2,NVEC2,Label='TMP2')
    call RHS_GET(NAS1,NIS1,LVEC1,TMP1)
    call RHS_GET(NAS2,nCol,LVEC2,TMP2)
    call OFFDNS(ISYM1,ICASE1,ISYM2,ICASE2,WEC1,NWEC1,TMP1,nVEC1,DPT2,mDPT2,TMP2,nVEC2,jLo,jHi,LISTS,size(LISTS,kind=iwp))
    call mma_deallocate(TMP1)
    call mma_deallocate(TMP2)
  else
# endif
    call OFFDNS(ISYM1,ICASE1,ISYM2,ICASE2,WEC1,NWEC1,GA_Arrays(LVEC1)%A,size(GA_Arrays(LVEC1)%A,kind=iwp),DPT2,MDPT2, &
                GA_Arrays(LVEC2)%A,size(GA_Arrays(LVEC2)%A,kind=iwp),jLo,jHi,LISTS,size(LISTS,kind=iwp))
# ifdef _MOLCAS_MPP_
  end if
# endif

end subroutine Off

subroutine TRDNS2O_H()
  ! The couplings with case H for a single-state gradient with case H in chunks (serial; IVEC = iVecX with the
  ! amplitudes T and JVEC = iVecR with lambda, both in the contravariant standard representation here). Per batch of
  ! case H (Schur_H_Get: x_H, lambda_H) and loop ILOOP, the blocks of the cases that couple to case H (D, E, G) are
  ! read and multiplied with the columns of the batch (OFFDNS with the column range). These blocks are read once per
  ! batch and loop instead of once per loop. The right vector of loop ILOOP for case H is x_H (ILOOP = 1) or
  ! SCAL x_H + lambda_H (ILOOP = 2), as Cpl_Read_Vec forms it.

  integer(kind=iwp) :: iB, jHi, jLo, kC1, kC2, kL, kS1, kS2, lgL, lgX, nB
  logical(kind=iwp) :: Any_H

  if ((IVEC == JVEC) .or. (.not. H0)) call SysAbendMsg('TRDNS2O_H','case H in chunks','gradient (T, lambda) only')
  nB = Schur_H_nBatch()
  ! Both vectors are already in the contravariant representation
  call Schur_H_Get_Begin(JVEC,InC=.true.)
  do iB=1,nB
    call Schur_H_Get(iB,IVEC)
    ! Get_V1 and Off read ILOOP, ICASE1, ISYM1, ICASE2, ISYM2 of the host: set from the local loop indices
    do kL=1,NLOOP
      ILOOP = kL
      do kC1=1,iCaseH1-1
        ICASE1 = kC1
        if ((Cpl_Code(iCaseH1,ICASE1,H0) == 0) .and. (Cpl_Code(iCaseH2,ICASE1,H0) == 0)) cycle
        do kS1=1,NSYM
          ISYM1 = kS1
          if (.not. Cpl_Block(ICASE1,ISYM1,NAS1,NIS1)) cycle
          ! Any column of the batch that this block couples to?
          Any_H = .false.
          do kC2=iCaseH1,iCaseH2
            if (Cpl_Code(kC2,ICASE1,H0) == 0) cycle
            do kS2=1,NSYM
              call Schur_H_Chunk(kS2,kC2,lgX,lgL,jLo,jHi)
              if (lgX /= 0) Any_H = .true.
            end do
          end do
          if (.not. Any_H) cycle
          call Get_V1()
          do kC2=iCaseH1,iCaseH2
            ICASE2 = kC2
            if (Cpl_Code(ICASE2,ICASE1,H0) == 0) cycle
            do kS2=1,NSYM
              ISYM2 = kS2
              call Schur_H_Chunk_Vec(ISYM2,ICASE2,ILOOP == 2,SCAL,LVEC2,jLo,jHi)
              if (LVEC2 == 0) cycle
              NAS2 = nASup(ISYM2,ICASE2)
              call Off(jLo,jHi)
              call RHS_FREE(LVEC2)
            end do
          end do
          call RHS_FREE(LVEC1)
          call mma_deallocate(WEC1)
        end do
      end do
    end do
  end do
  call Schur_H_Get_Free()

end subroutine TRDNS2O_H

end subroutine TRDNS2O
