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
! Copyright (C) 1994,1999, Per Ake Malmqvist                           *
!               2026, Roland Lindh                                     *
!***********************************************************************

module Sigma_Passes
! Building blocks of the CASPT2 sigma operation (H0-E0)*|IVEC>, split out of SIGMA_CASPT2 so that they are
! shared by SIGMA_CASPT2 and the Schur-complement solver (Schur_Solver), which eliminates case H (12,13).
! The coupled case pairs are looped over with Case_Pairs (Cpl_Block, Cpl_Range, ...) and Cpl_Code.
!
!  Sgm_Init : start of a sigma operation (flop counters).
!  Sgm_Fock_Setup / Sgm_Fock_Free : off-diagonal Fock blocks FIT, FTI, FIA, FAI, FTA, FAT (module Fockof).
!  Sgm_Lower(ALPHA,IVEC,JVEC,ICLO,ICHI[,IVECH,FACTH,RESH]) :
!       JVEC(c1) += ALPHA * H(c1,c2) IVEC(c2), c1 < c2, ICLO <= c2 <= ICHI (IMLTOP=0; IVEC in contravariant,
!       JVEC in covariant representation). If IVECH is given, the case-H sources (c2 = 12,13) are taken from
!       IVECH, scaled by FACTH, and with RESH=.true. first multiplied in memory by D_H^-1 (as PRESDIA).
!  Sgm_Upper(ALPHA,IVEC,JVEC,ICLO,ICHI,JVECH[,ZEROH]) :
!       JVEC(c2) += ALPHA * H(c2,c1) IVEC(c1), c1 < c2, ICLO <= c2 <= ICHI (IMLTOP=1); contributions to
!       case H go to JVECH. With ZEROH=.true. the case-H blocks of JVECH are not read: each is set to zero when
!       first touched, i.e. JVECH_H := ALPHA*H_HR*IVEC on the blocks touched (exactly those read by the
!       corresponding Sgm_Lower); blocks not touched are left as they are.
!  IVECH or JVECH = iVecHCore selects the in-core case-H scratch (Sgm_HCore_*) instead of a vector on disk:
!  Sgm_Upper accumulates into it and Sgm_Lower uses it as it is (FACTH and RESH are then ignored; use
!  Sgm_HCore_Resdia). This keeps H_HR*p off the disk in the Schur solver (in parallel runs only with direct case H,
!  HDIRect: the blocks are then distributed global arrays).
!  With ICLO=1, ICHI=13 and JVECH=JVEC these are the two passes of SIGMA_CASPT2.
!  The in-core scratch holds either whole blocks (Sgm_HCore_Alloc) or, when case H does not fit in memory (HDIRect
!  with chunks, Schur_Solver), column ranges of blocks (Sgm_HCore_Alloc_Chunk; at most one range per block). Sgm_Upper
!  and Sgm_Lower then skip the case-H blocks that hold no columns and pass the column range to SGM, whose case-H
!  kernels work on that range only. Sgm_HCore_Cols gives the range of a block (1..NISUP for a whole block).
!  Sgm_Sigma(ALPHA,BETA,IVEC,JVEC[,IVECH]) : the complete sigma operation of SIGMA_CASPT2 (SR basis), or with
!       IVECH its R part with the case-H sources from IVECH (for the lambda equation with direct case H).

#include "macros.fh"

use Index_Functions, only: nTri_Elem
use Fockof, only: FAI, FAI_Full, FAT, FAT_Full, FIA, FIA_Full, FIT, FIT_Full, FTA, FTA_Full, FTI, FTI_Full, IOFFIA, IOFFIT, IOFFTA
use Case_Pairs, only: Cpl_Block, Cpl_D_Arrays, Cpl_N1, Cpl_Range, Cpl_Spec1
use EQSOLV, only: Cpl_Code, iCaseH1, iCaseH2, IDBMAT
use Sigma_data, only: IFTEST, NFDXP, NFMV, NFR1, NFSCA
use fake_GA, only: Allocate_GA_Array, Deallocate_GA_Array, GA_Arrays
use caspt2_global, only: FIFA, LISTS, LUSBT
use Orbital_Spaces, only: nAsh
use caspt2_module, only: CPUSGM, MaxIt, nASup, nCases, nInDep, nIsh, nISup, nOrb, nSsh, nSym, ThrShn, ThrShS, TIOSGM
use BLAS_wrappers, only: ddot_
use stdalloc, only: mma_allocate, mma_deallocate, mma_maxDBLE
use Constants, only: Zero, One
use Definitions, only: wp, iwp, u6

implicit none
private

! Handle iVecHCore in place of a vector number selects the in-core case-H scratch
integer(kind=iwp), parameter :: iVecHCore = -1
! lgHC(iSym,iCase): handle (RHS_ALLO) of the in-core block of case iCase (H), symmetry iSym (0: not allocated)
integer(kind=iwp) :: lgHC(8,iCaseH1:iCaseH2) = 0
! jHC(1:2,iSym,iCase): first and last column of the block held by lgHC(iSym,iCase) (whole block: 1, NISUP; none: 0, 0)
integer(kind=iwp) :: jHC(2,8,iCaseH1:iCaseH2) = 0
! The in-core case-H scratch is allocated (Sgm_HCore_Alloc or Sgm_HCore_Alloc_Chunk)
logical(kind=iwp) :: HInCore = .false.

public :: HInCore, iVecHCore, Sgm_Fock_Free, Sgm_Fock_Setup, Sgm_HCore_Alloc, Sgm_HCore_Alloc_Chunk, Sgm_HCore_Block, &
          Sgm_HCore_Cols, Sgm_HCore_Free, Sgm_HCore_Resdia, Sgm_HCore_Zero, Sgm_Init, Sgm_Lower, Sgm_Sigma, Sgm_Upper

contains

subroutine Sgm_Sigma(ALPHA,BETA,IVEC,JVEC,IVECH)
  ! |JVEC> := BETA*|JVEC> + ALPHA*(H0-E0)*|IVEC>, both vectors in the SR basis (eigenbasis of the diagonal of H0)
  ! on LURHS: the diagonal (PSGMDIA), then the two coupling passes in the standard representation. This is
  ! SIGMA_CASPT2.
  ! With IVECH (vector or iVecHCore), the case-H sources are taken from IVECH and the case-H targets are left
  ! out (no R -> H contributions): the R part of the sigma operation with case H in memory (Schur_Solver,
  ! lambda equation with direct case H; the vector utilities are then restricted to cases 1-11).
  ! ALPHA, BETA  in  factors
  ! IVEC         in  source vector; unchanged on exit (the rows that the transformations do not recover are
  !                  restored, see BackupVecs)
  ! JVEC         in  target vector
  ! IVECH        in  optional: vector holding the case-H sources

  use Vec_Backup, only: BackupVecs

  real(kind=wp), intent(in) :: ALPHA, BETA
  integer(kind=iwp), intent(in) :: IVEC, JVEC
  integer(kind=iwp), intent(in), optional :: IVECH
  real(kind=wp) :: CPU, CPU0, CPU1, TIO, TIO0, TIO1
  real(kind=wp), allocatable :: VecKeep(:)

  ! Flop counters
  call Sgm_Init()
  ! First compute diagonal block contributions:
  call PSGMDIA(ALPHA,BETA,IVEC,JVEC)
  if (ALPHA == Zero) return
  if (MAXIT == 0) return
  ! From now on, scaling with BETA is already done.

  ! Keep the rows of the vector that the transformation below does not recover (see BackupVecs)
  call BackupVecs(1,IVEC,VecKeep)

  ! Transform to standard representation:
  call PTRTOC(0,IVEC,IVEC)
  call PTRTOC(1,JVEC,JVEC)

  ! Set up non-diagonal blocks of Fock matrix:
  call Sgm_Fock_Setup()

  call TIMING(CPU0,CPU,TIO0,TIO)
  if (present(IVECH)) then
    call Sgm_Lower(ALPHA,IVEC,JVEC,1,NCASES,IVECH)
    call Sgm_Upper(ALPHA,IVEC,JVEC,1,iCaseH1-1,JVEC)
  else
    ! Pass 1 (IMLTOP=0): lower case index gets contributions from higher cases.
    call Sgm_Lower(ALPHA,IVEC,JVEC,1,NCASES)
    ! Pass 2 (IMLTOP=1): higher case index gets contributions from lower cases.
    call Sgm_Upper(ALPHA,IVEC,JVEC,1,NCASES,JVEC)
  end if
  call TIMING(CPU1,CPU,TIO1,TIO)
  CPUSGM = CPUSGM+(CPU1-CPU0)
  TIOSGM = TIOSGM+(TIO1-TIO0)

  call Sgm_Fock_Free()

  ! Transform contrav C  to eigenbasis of H0(diag):
  call PTRTOSR(1,IVEC,IVEC)
  call BackupVecs(2,IVEC,VecKeep)
  ! Transform covar. sigma to eigenbasis of H0(diag):
  call PTRTOSR(0,JVEC,JVEC)

end subroutine Sgm_Sigma

subroutine Sgm_Init()
  ! Start of a sigma operation: reset the flop counters (printed by SIGMA_CASPT2 with _DEBUGPRINT_).

  IFTEST = 0
  NFSCA = 0
  NFDXP = 0
  NFMV = 0
  NFR1 = 0

end subroutine Sgm_Init

subroutine Sgm_Fock_Setup()
  ! Set up the non-diagonal blocks of the Fock matrix (and their transposes) used by the coupling passes.

  integer(kind=iwp) :: IFIFA, ISYM, NA, NFIA, NFIT, NFTA, NI, NO, NS

  ! SVC: add transposed fock matrix blocks
  NFIT = 0
  NFIA = 0
  NFTA = 0
  do ISYM=1,NSYM
    NI = NISH(ISYM)
    NA = NASH(ISYM)
    NS = NSSH(ISYM)
    IOFFIT(ISYM) = NFIT
    IOFFIA(ISYM) = NFIA
    IOFFTA(ISYM) = NFTA
    NFIT = NFIT+NA*NI
    NFIA = NFIA+NS*NI
    NFTA = NFTA+NS*NA
  end do
  NFIT = NFIT+1 !?
  NFIA = NFIA+1 !?
  NFTA = NFTA+1 !?

  call mma_allocate(FIT_Full,NFIT,Label='FIT_Full')
  call mma_allocate(FTI_Full,NFIT,Label='FTI_Full')

  call mma_allocate(FIA_Full,NFIA,Label='FIA_Full')
  call mma_allocate(FAI_Full,NFIA,Label='FAI_Full')

  call mma_allocate(FTA_Full,NFTA,Label='FTA_Full')
  call mma_allocate(FAT_Full,NFTA,Label='FAT_Full')

  IFIFA = 1
  do ISYM=1,NSYM
    NI = NISH(ISYM)
    NA = NASH(ISYM)
    NS = NSSH(ISYM)
    NO = NORB(ISYM)

    if (NO > 0) then
      FIT(ISYM)%A(1:NA*NI) => FIT_Full(IOFFIT(ISYM)+1:IOFFIT(ISYM)+NA*NI)
      FTI(ISYM)%A(1:NA*NI) => FTI_Full(IOFFIT(ISYM)+1:IOFFIT(ISYM)+NA*NI)

      FIA(ISYM)%A(1:NS*NI) => FIA_Full(IOFFIA(ISYM)+1:IOFFIA(ISYM)+NS*NI)
      FAI(ISYM)%A(1:NS*NI) => FAI_Full(IOFFIA(ISYM)+1:IOFFIA(ISYM)+NS*NI)

      FTA(ISYM)%A(1:NS*NA) => FTA_Full(IOFFTA(ISYM)+1:IOFFTA(ISYM)+NS*NA)
      FAT(ISYM)%A(1:NS*NA) => FAT_Full(IOFFTA(ISYM)+1:IOFFTA(ISYM)+NS*NA)

      call FBLOCK(FIFA(IFIFA),NO,NI,NA,NS,FIT(ISYM)%A(:),FTI(ISYM)%A(:),FIA(ISYM)%A(:),FAI(ISYM)%A(:),FTA(ISYM)%A(:),FAT(ISYM)%A(:))

      IFIFA = IFIFA+nTri_Elem(NO)
    end if

  end do

end subroutine Sgm_Fock_Setup

subroutine Sgm_Fock_Free()
  ! Free the off-diagonal Fock blocks of Sgm_Fock_Setup.

  integer(kind=iwp) :: iSym

  call mma_deallocate(FIT_Full)
  call mma_deallocate(FTI_Full)
  call mma_deallocate(FIA_Full)
  call mma_deallocate(FAI_Full)
  call mma_deallocate(FTA_Full)
  call mma_deallocate(FAT_Full)
  do iSym=1,nSym
    nullify(FIT(iSym)%A,FTI(iSym)%A,FIA(iSym)%A,FAI(iSym)%A,FTA(iSym)%A,FAT(iSym)%A)
  end do

end subroutine Sgm_Fock_Free

subroutine Sgm_Lower(ALPHA,IVEC,JVEC,ICLO,ICHI,IVECH,FACTH,RESH,IC1LO,IC1HI)
  ! Pass IMLTOP=0, see the module header.
  ! ALPHA       in  scale factor
  ! IVEC, JVEC  in  source (contravariant) and target (covariant) vectors; JVEC may equal IVEC if the
  !                 source cases ICLO..ICHI and the target cases do not overlap
  ! ICLO, ICHI  in  range of the source cases c2
  ! IVECH       in  optional: vector (or iVecHCore) holding the case-H sources
  ! FACTH       in  optional: scale factor of the case-H sources
  ! RESH        in  optional: multiply the case-H sources by D_H^-1 first
  ! IC1LO, IC1HI in optional: only the target cases c1 in IC1LO..IC1HI (default 1..11; the sweeps of the SGS
  !                 preconditioner in Schur_Solver run one target case at a time)

  real(kind=wp), intent(in) :: ALPHA
  integer(kind=iwp), intent(in) :: IVEC, JVEC, ICLO, ICHI
  integer(kind=iwp), intent(in), optional :: IVECH, IC1LO, IC1HI
  real(kind=wp), intent(in), optional :: FACTH
  logical(kind=iwp), intent(in), optional :: RESH
  integer(kind=iwp) :: I1HI, I1LO, IC2HI, IC2LO, iCASE1, iCase2, IMLTOP, ISRC, ISYM1, ISYM2, jHi, jLo, lCX, lg_CX, lg_Sgm2, &
                       lg_SgmX, NAS1, NAS2, NC2, nCX, NIS1, NIS2, nSgm1, nSgm2
  real(kind=wp) :: XTST
  logical(kind=iwp) :: IsH, UseHC
  real(kind=wp), allocatable :: SGM1(:), SGM2(:)
  real(kind=wp), external :: RHS_DDot

  IMLTOP = 0
  ICASE2 = 0
  call C1_Range(I1LO,I1HI,IC1LO,IC1HI)
  ! Loop over types and symmetry block of sigma vector:
  do ICASE1=I1LO,I1HI
    if (.not. Cpl_Range(ICASE1,ICLO,ICHI,IC2LO,IC2HI)) cycle
    do ISYM1=1,NSYM
      if (.not. Cpl_Block(ICASE1,ISYM1,NAS1,NIS1)) cycle
      NSGM2 = NIS1*NAS1

      call mma_allocate(SGM2,NSGM2,Label='SGM2')
      SGM2(:) = Zero

      NSGM1 = Cpl_N1(ICASE1,ISYM1,NIS1)
      call mma_allocate(SGM1,max(1,NSGM1),LABEL='SGM1')
      SGM1(:) = Zero

      do ICASE2=IC2LO,IC2HI
        if (Cpl_Code(ICASE2,ICASE1,.true.) == 0) cycle
        do ISYM2=1,NSYM
          if (.not. Cpl_Block(ICASE2,ISYM2,NAS2,NIS2)) cycle
          NCX = NIS2*NAS2

          IsH = (ICASE2 == iCaseH1) .or. (ICASE2 == iCaseH2)
          UseHC = .false.
          if (present(IVECH)) UseHC = IsH .and. (IVECH == iVecHCore)
          ! Columns of the case-H source block held by the array (the in-core scratch may hold a chunk)
          jLo = 1
          jHi = NIS2
          if (UseHC) then
            lg_CX = lgHC(ISYM2,ICASE2)
            ! Block not in the in-core scratch (chunks of another batch): no contribution in this pass
            if (lg_CX == 0) cycle
            jLo = jHC(1,ISYM2,ICASE2)
            jHi = jHC(2,ISYM2,ICASE2)
          else
            call RHS_ALLO(NAS2,NIS2,lg_CX)
            ISRC = IVEC
            if (present(IVECH) .and. IsH) ISRC = IVECH
            call RHS_READ(NAS2,NIS2,lg_CX,ICASE2,ISYM2,ISRC)
            if (present(RESH) .and. IsH) then
              if (RESH) call Resdia_H(ISYM2,ICASE2,lg_CX,1,NIS2)
            end if
            if (present(FACTH) .and. IsH) then
              if (FACTH /= One) call RHS_SCAL(NAS2,NIS2,lg_CX,FACTH)
            end if
          end if
          ! SVC: for case H (12,13) we can now pass the distributed array ID to
          ! the SGM subroutines
          NC2 = jHi-jLo+1
          if (IsH) then
            LCX = lg_CX
            XTST = RHS_DDOT(NAS2,NC2,lg_CX,lg_CX)
          else
            LCX = Allocate_GA_Array(NCX,'CX')
            call RHS_GET(NAS2,NIS2,lg_CX,GA_Arrays(LCX)%A)
            call RHS_FREE(lg_CX)
            XTST = DDOT_(NCX,GA_Arrays(LCX)%A,1,GA_Arrays(LCX)%A,1)
          end if

          if (XTST > 1.0e12_wp) then
            write(u6,'(1x,a,6i10)') ' SIGMA A. ICASE2,ISYM2:',ICASE2,ISYM2
            call Crash()
          end if

#         ifdef _DEBUGPRINT_
          write(u6,*) ' ISYM1,ICASE1:',ISYM1,ICASE1
          write(u6,*) ' ISYM2,ICASE2:',ISYM2,ICASE2
          write(u6,*) ' SIGMA calling SGM with IMLTOP=',IMLTOP
#         endif
          ! Compute contribution SGM2 <- CX, and SGM1 <- CX  if any
          call SGM(IMLTOP,ISYM1,ICASE1,ISYM2,ICASE2,SGM1,size(SGM1,kind=iwp),SGM2,size(SGM2,kind=iwp),LCX,jLo,jHi,LISTS, &
                   size(LISTS,kind=iwp))

          if (IsH) then
            if (.not. UseHC) call RHS_FREE(lg_CX)
          else
            call Deallocate_GA_Array(LCX)
          end if

          ! Check for colossal values of SGM2 and SGM1
          XTST = DDOT_(NSGM2,SGM2,1,SGM2,1)
          if (XTST > 1.0e12_wp) then
            write(u6,'(1x,a,6i10)') ' SIGMA B. ICASE1,ISYM1:',ICASE1,ISYM1
            write(u6,'(1x,a,6i10)') '          ICASE2,ISYM2:',ICASE2,ISYM2
            call Crash()
          end if

          if (NSGM1 > 0) then
            XTST = DDOT_(NSGM1,SGM1,1,SGM1,1)
            if (XTST > 1.0e12_wp) then
              write(u6,'(1x,a,6i10)') ' SIGMA B2. ICASE1,ISYM1:',ICASE1,ISYM1
              write(u6,'(1x,a,6i10)') '           ICASE2,ISYM2:',ICASE2,ISYM2
              call Crash()
            end if
          end if

        end do
      end do

      !-SVC: sum the replicate arrays:
      if (NSGM2 > 0) call GADGOP(SGM2,NSGM2,'+')

      if (NSGM1 > 0) call GADGOP(SGM1,NSGM1,'+')

      ! If there are 1-electron contributions, add them into the 2-el
      ! part (This requires a non-empty active space.)
      if (NSGM1 > 0) then
        call Cpl_Spec1(IMLTOP,ICASE1,ISYM1,SGM2,size(SGM2,kind=iwp),SGM1,size(SGM1,kind=iwp))

        XTST = DDOT_(NSGM2,SGM2,1,SGM2,1)
        if (XTST > 1.0e12_wp) then
          write(u6,'(1x,a,6i10)') ' SIGMA C. ICASE1,ISYM1:',ICASE1,ISYM1
          call Crash()
        end if

      end if
      call mma_deallocate(SGM1)

      !-SVC: no need for the replicate arrays any more, fall back to one array
      call RHS_ALLO(NAS1,NIS1,lg_SGM2)
      call RHS_PUT(NAS1,NIS1,lg_SGM2,SGM2)
      call mma_deallocate(SGM2)

      ! Add to sigma array. Multiply by S to  lower index.
      call RHS_ALLO(NAS1,NIS1,lg_SGMX)
      call RHS_READ(NAS1,NIS1,lg_SGMX,ICASE1,ISYM1,JVEC)

      XTST = RHS_DDOT(NAS1,NIS1,lg_SGMX,lg_SGMX)
      if (XTST > 1.0e12_wp) then
        write(u6,'(1x,a,6i10)') ' SIGMA D. ICASE1,ISYM1:',ICASE1,ISYM1
        write(u6,'(1x,a,6i10)') '          ICASE2,ISYM2:',ICASE2,ISYM2
        call Crash()
      end if

      call RHS_STRANS(NAS1,NIS1,ALPHA,lg_SGM2,lg_SGMX,ICASE1,ISYM1)
      call RHS_FREE(lg_SGM2)

      XTST = RHS_DDOT(NAS1,NIS1,lg_SGMX,lg_SGMX)
      if (XTST > 1.0e12_wp) then
        write(u6,'(1x,a,6i10)') ' SIGMA E. ICASE1,ISYM1:',ICASE1,ISYM1
        write(u6,'(1x,a,6i10)') '          ICASE2,ISYM2:',ICASE2,ISYM2
        call Crash()
      end if

      ! Write SGMX to disk.
      call RHS_SAVE(NAS1,NIS1,lg_SGMX,ICASE1,ISYM1,JVEC)
      call RHS_FREE(lg_SGMX)
    end do
  end do

end subroutine Sgm_Lower

subroutine Sgm_Upper(ALPHA,IVEC,JVEC,ICLO,ICHI,JVECH,ZEROH,IC1LO,IC1HI)
  ! Pass IMLTOP=1, see the module header.
  ! ALPHA       in  scale factor
  ! IVEC, JVEC  in  source (contravariant) and target (covariant) vectors
  ! ICLO, ICHI  in  range of the target cases c2
  ! JVECH       in  vector (or iVecHCore) receiving the case-H contributions
  ! ZEROH       in  optional: do not read the case-H blocks of JVECH, start each from zero
  ! IC1LO, IC1HI in optional: only the source cases c1 in IC1LO..IC1HI (default 1..11; the sweeps of the SGS
  !                 preconditioner in Schur_Solver run one source case at a time)

  real(kind=wp), intent(in) :: ALPHA
  integer(kind=iwp), intent(in) :: IVEC, JVEC, ICLO, ICHI, JVECH
  logical(kind=iwp), intent(in), optional :: ZEROH
  integer(kind=iwp), intent(in), optional :: IC1LO, IC1HI
  integer(kind=iwp) :: I1HI, I1LO, IC2HI, IC2LO, iCASE1, iCase2, IMLTOP, ISYM1, ISYM2, jHi, jLo, lg_CX, lg_D2, lg_SgmX, lSgmX, &
                       NAS1, NAS2, NC2, ND1, NIS1, NIS2, nSgmX
  real(kind=wp) :: XTST
  logical(kind=iwp) :: HDone(8,iCaseH1:iCaseH2), IsH, NoRead
  real(kind=wp), allocatable :: D1(:), D2(:)
  real(kind=wp), external :: RHS_DDot

  IMLTOP = 1
  ICASE2 = 0
  call C1_Range(I1LO,I1HI,IC1LO,IC1HI)
  NoRead = .false.
  if (present(ZEROH)) NoRead = ZEROH
  HDone(:,:) = .false.
  ! Loop over types and symmetry block of CX vector:
  do ICASE1=I1LO,I1HI
    if (.not. Cpl_Range(ICASE1,ICLO,ICHI,IC2LO,IC2HI)) cycle
    do ISYM1=1,NSYM
      if (.not. Cpl_Block(ICASE1,ISYM1,NAS1,NIS1)) cycle

      call RHS_ALLO(NAS1,NIS1,lg_D2)
      call RHS_SCAL(NAS1,NIS1,lg_D2,Zero)
      ! Contract S*CX to form D2. Also form D1 from D2, if needed.

      call RHS_ALLO(NAS1,NIS1,lg_CX)
      call RHS_READ(NAS1,NIS1,lg_CX,ICASE1,ISYM1,IVEC)

      XTST = RHS_DDOT(NAS1,NIS1,lg_CX,lg_CX)
      if (XTST > 1.0e12_wp) then
        write(u6,'(1x,a,6i10)') ' SIGMA F. ICASE1,ISYM1:',ICASE1,ISYM1
        call Crash()
      end if

      call RHS_STRANS(NAS1,NIS1,ALPHA,lg_CX,lg_D2,ICASE1,ISYM1)
      call RHS_FREE(lg_CX)

      !PAM Sanity check:
      XTST = RHS_DDOT(NAS1,NIS1,lg_D2,lg_D2)
      if (XTST > 1.0e12_wp) then
        write(u6,'(1x,a,6i10)') ' SIGMA G1 ICASE1,ISYM1:',ICASE1,ISYM1
        write(u6,'(1x,a,6i10)') '          ICASE2,ISYM2:',ICASE2,ISYM2
        call Crash()
      end if

      call Cpl_D_Arrays(ICASE1,ISYM1,NAS1,NIS1,lg_D2,D2,D1,ND1)

      if (ND1 > 0) then
        XTST = DDOT_(ND1,D1,1,D1,1)
        if (XTST > 1.0e12_wp) then
          write(u6,'(1x,a,6i10)') ' SIGMA G2 ICASE1,ISYM1:',ICASE1,ISYM1
          write(u6,'(1x,a,6i10)') '          ICASE2,ISYM2:',ICASE2,ISYM2
          call Crash()
        end if
      end if

      do ICASE2=IC2LO,IC2HI
        if (Cpl_Code(ICASE2,ICASE1,.true.) == 0) cycle
        do ISYM2=1,NSYM
          if (.not. Cpl_Block(ICASE2,ISYM2,NAS2,NIS2)) cycle
          NSGMX = NIS2*NAS2

          IsH = (ICASE2 == iCaseH1) .or. (ICASE2 == iCaseH2)
          ! Columns of the case-H target block held by the array (the in-core scratch may hold a chunk)
          jLo = 1
          jHi = NIS2
          if (IsH) then
            if (JVECH == iVecHCore) then
              lg_SGMX = lgHC(ISYM2,ICASE2)
              ! Block not in the in-core scratch (chunks of another batch): no contribution in this pass
              if (lg_SGMX == 0) cycle
              jLo = jHC(1,ISYM2,ICASE2)
              jHi = jHC(2,ISYM2,ICASE2)
            else
              call RHS_ALLO(NAS2,NIS2,lg_SGMX)
              if (NoRead .and. (.not. HDone(ISYM2,ICASE2))) then
                call RHS_SCAL(NAS2,NIS2,lg_SGMX,Zero)
              else
                call RHS_READ(NAS2,NIS2,lg_SGMX,ICASE2,ISYM2,JVECH)
              end if
            end if
            HDone(ISYM2,ICASE2) = .true.
            LSGMX = lg_SGMX
          else
            LSGMX = Allocate_GA_Array(NSGMX,'SGMX')
          end if

#         ifdef _DEBUGPRINT_
          write(u6,*) ' ISYM1,ICASE1:',ISYM1,ICASE1
          write(u6,*) ' ISYM2,ICASE2:',ISYM2,ICASE2
          write(u6,*) ' SIGMA calling SGM with IMLTOP=',IMLTOP
#         endif
          ! Compute contribution SGMX <- D2, and SGMX <- D1  if any
          call SGM(IMLTOP,ISYM1,ICASE1,ISYM2,ICASE2,D1,size(D1,kind=iwp),D2,size(D2,kind=iwp),LSGMX,jLo,jHi,LISTS, &
                   size(LISTS,kind=iwp))

          NC2 = jHi-jLo+1
          if (IsH) then
            XTST = RHS_DDOT(NAS2,NC2,lg_SGMX,lg_SGMX)
          else
            XTST = DDOT_(NSGMX,GA_Arrays(LSGMX)%A,1,GA_Arrays(LSGMX)%A,1)
          end if

          if (XTST > 1.0e12_wp) then
            write(u6,'(1x,a,6i10)') ' SIGMA I. ICASE1,ISYM1:',ICASE1,ISYM1
            write(u6,'(1x,a,6i10)') '          ICASE2,ISYM2:',ICASE2,ISYM2
            call Crash()
          end if

          !-SVC: no need for the replicate arrays any more, fall back to one array
          if (IsH) then
            if (JVECH /= iVecHCore) then
              call RHS_SAVE(NAS2,NIS2,lg_SGMX,ICASE2,ISYM2,JVECH)
              call RHS_FREE(lg_SGMX)
            end if
          else
            call GADGOP(GA_Arrays(LSGMX)%A,NSGMX,'+')
            call RHS_ALLO(NAS2,NIS2,lg_SGMX)
            call RHS_READ(NAS2,NIS2,lg_SGMX,ICASE2,ISYM2,JVEC)
            call RHS_ADD(NAS2,NIS2,lg_SGMX,GA_Arrays(LSGMX)%A)
            call Deallocate_GA_Array(LSGMX)
            call RHS_SAVE(NAS2,NIS2,lg_SGMX,ICASE2,ISYM2,JVEC)
            call RHS_FREE(lg_SGMX)
          end if
        end do
      end do
      call mma_deallocate(D2)
      call mma_deallocate(D1)
    end do
  end do

end subroutine Sgm_Upper

subroutine C1_Range(I1LO,I1HI,IC1LO,IC1HI)
  ! The range I1LO..I1HI of the cases c1 of a pass (Sgm_Lower, Sgm_Upper): 1..11, restricted by IC1LO, IC1HI if present
  ! I1LO, I1HI    out  range
  ! IC1LO, IC1HI  in   optional: bounds

  integer(kind=iwp), intent(out) :: I1LO, I1HI
  integer(kind=iwp), intent(in), optional :: IC1LO, IC1HI

  I1LO = 1
  I1HI = 11
  if (present(IC1LO)) I1LO = max(1,IC1LO)
  if (present(IC1HI)) I1HI = min(11,IC1HI)

end subroutine C1_Range

subroutine Sgm_HCore_Alloc(OnDisk,Par)
  ! Allocate the in-core case-H scratch if it fits comfortably in the memory left (3/4 of it at most);
  ! otherwise HInCore stays false and the Schur solver uses a vector on disk instead. In parallel runs only with
  ! Par (direct case H): the blocks are distributed global arrays, each process needs its share of them, and all
  ! processes take the same decision (the memory test is reduced over the processes).
  ! OnDisk  in  do not allocate, keep the scratch on disk (keyword SCHDisk, used to test that path)
  ! Par     in  optional: allow the in-core scratch in parallel runs (default .false.)

# ifdef _MOLCAS_MPP_
  use Para_Info, only: Is_Real_Par, nProcs
# endif

  logical(kind=iwp), intent(in) :: OnDisk
  logical(kind=iwp), intent(in), optional :: Par
  integer(kind=iwp) :: iCase, iSym, MaxMem, NH, NPr
  real(kind=wp) :: NoFit(1)

# ifndef _MOLCAS_MPP_
  unused_opt(Par)
# endif

  HInCore = .false.
  if (OnDisk) return
  NPr = 1
# ifdef _MOLCAS_MPP_
  if (Is_Real_Par()) then
    if (.not. present(Par)) return
    if (.not. Par) return
    NPr = nProcs
  end if
# endif
  NH = 0
  do iCase=iCaseH1,iCaseH2
    do iSym=1,nSym
      if (NINDEP(iSym,iCase) > 0) NH = NH+NASUP(iSym,iCase)*NISUP(iSym,iCase)
    end do
  end do
  ! Share of one process (the global arrays are distributed by columns)
  NH = (NH+NPr-1)/NPr
  call mma_maxDBLE(MaxMem)
  NoFit(1) = Zero
  if (4*NH > 3*MaxMem) NoFit(1) = One
# ifdef _MOLCAS_MPP_
  if (Is_Real_Par()) call GADGOP(NoFit,1,'max')
# endif
  if (NoFit(1) > Zero) return
  lgHC(:,:) = 0
  jHC(:,:,:) = 0
  do iCase=iCaseH1,iCaseH2
    do iSym=1,nSym
      if (NINDEP(iSym,iCase)*NASUP(iSym,iCase)*NISUP(iSym,iCase) == 0) cycle
      call RHS_ALLO(NASUP(iSym,iCase),NISUP(iSym,iCase),lgHC(iSym,iCase))
      jHC(:,iSym,iCase) = [1,NISUP(iSym,iCase)]
    end do
  end do
  HInCore = .true.

end subroutine Sgm_HCore_Alloc

subroutine Sgm_HCore_Alloc_Chunk(iSym,iCase,jLo,jHi)
  ! Add the columns jLo..jHi of the case-H block (iSym,iCase) to the in-core scratch (HDIRect with chunks, decided
  ! and sized by Schur_Solver; the memory test is the caller's). A block holds at most one column range: call
  ! Sgm_HCore_Free first when the scratch moves to the next batch of chunks. In parallel runs the chunk is a global
  ! array distributed by columns, like a whole block. The new chunk is not initialized.
  ! iSym, iCase  in  block (iCase = iCaseH1 or iCaseH2), non-empty
  ! jLo, jHi     in  first and last column of the chunk, 1 <= jLo <= jHi <= NISUP

  integer(kind=iwp), intent(in) :: iSym, iCase, jLo, jHi
  character(len=80) :: Line

  if ((lgHC(iSym,iCase) /= 0) .or. (jLo < 1) .or. (jHi < jLo) .or. (jHi > NISUP(iSym,iCase)) .or. &
      (NINDEP(iSym,iCase)*NASUP(iSym,iCase) == 0)) then
    write(Line,'(a,4(1x,i0))') 'invalid chunk (iSym, iCase, jLo, jHi):',iSym,iCase,jLo,jHi
    call SysAbendMsg('Sgm_HCore_Alloc_Chunk',trim(Line),' ')
  end if
  call RHS_ALLO(NASUP(iSym,iCase),jHi-jLo+1,lgHC(iSym,iCase))
  jHC(:,iSym,iCase) = [jLo,jHi]
  HInCore = .true.

end subroutine Sgm_HCore_Alloc_Chunk

subroutine Sgm_HCore_Free()
  ! Free the in-core case-H scratch, if allocated.

  integer(kind=iwp) :: iCase, iSym

  if (.not. HInCore) return
  do iCase=iCaseH1,iCaseH2
    do iSym=1,nSym
      if (lgHC(iSym,iCase) /= 0) call RHS_FREE(lgHC(iSym,iCase))
      lgHC(iSym,iCase) = 0
      jHC(:,iSym,iCase) = 0
    end do
  end do
  HInCore = .false.

end subroutine Sgm_HCore_Free

function Sgm_HCore_Block(iSym,iCase) result(lg)
  ! Handle (RHS_ALLO) of the in-core case-H block (iSym,iCase); 0 if it is not allocated.
  ! iSym, iCase  in  symmetry and case (iCaseH1 or iCaseH2) of the block

  integer(kind=iwp) :: lg
  integer(kind=iwp), intent(in) :: iSym, iCase

  lg = lgHC(iSym,iCase)

end function Sgm_HCore_Block

subroutine Sgm_HCore_Cols(iSym,iCase,jLo,jHi)
  ! Columns jLo..jHi of the case-H block (iSym,iCase) held by the in-core scratch (1..NISUP for a whole block);
  ! jLo = jHi = 0 if the block holds none.
  ! iSym, iCase  in   block (iCase = iCaseH1 or iCaseH2)
  ! jLo, jHi     out  first and last column

  integer(kind=iwp), intent(in) :: iSym, iCase
  integer(kind=iwp), intent(out) :: jLo, jHi

  jLo = jHC(1,iSym,iCase)
  jHi = jHC(2,iSym,iCase)

end subroutine Sgm_HCore_Cols

subroutine Sgm_HCore_Zero()
  ! Set the in-core case-H scratch to zero.

  integer(kind=iwp) :: iCase, iSym

  do iCase=iCaseH1,iCaseH2
    do iSym=1,nSym
      if (lgHC(iSym,iCase) /= 0) call RHS_SCAL(NASUP(iSym,iCase),jHC(2,iSym,iCase)-jHC(1,iSym,iCase)+1,lgHC(iSym,iCase),Zero)
    end do
  end do

end subroutine Sgm_HCore_Zero

subroutine Sgm_HCore_Resdia(FACT)
  ! In-core scratch := FACT * D_H^-1 * scratch, element by element exactly as PRESDIA followed by RHS_SCAL.
  ! FACT  in  scale factor

  real(kind=wp), intent(in) :: FACT
  integer(kind=iwp) :: iCase, iSym

  do iCase=iCaseH1,iCaseH2
    do iSym=1,nSym
      if (lgHC(iSym,iCase) == 0) cycle
      call Resdia_H(iSym,iCase,lgHC(iSym,iCase),jHC(1,iSym,iCase),jHC(2,iSym,iCase))
      if (FACT /= One) call RHS_SCAL(NASUP(iSym,iCase),jHC(2,iSym,iCase)-jHC(1,iSym,iCase)+1,lgHC(iSym,iCase),FACT)
    end do
  end do

end subroutine Sgm_HCore_Resdia

subroutine Resdia_H(iSym,iCase,lg_V,jLo,jHi)
  ! Multiply the columns jLo..jHi of the case-H block (iSym,iCase) in memory by D_H^-1, element by element exactly
  ! as PRESDIA. For case H NINDEP = NASUP (no SR transformation). The denominators are read from LUSBT, record
  ! IDBMAT.
  ! iSym, iCase  in  symmetry and case (12 or 13) of the block
  ! lg_V         in  handle (RHS_ALLO) of the array holding the columns jLo..jHi of the block
  ! jLo, jHi     in  first and last column (1, NISUP for a whole block)

  integer(kind=iwp), intent(in) :: iSym, iCase, lg_V, jLo, jHi
  integer(kind=iwp) :: JD, NAS, NIS
  real(kind=wp) :: DOVL
  real(kind=wp), allocatable :: BD(:), ID(:)

  NAS = NASUP(iSym,iCase)
  NIS = NISUP(iSym,iCase)
  if (NINDEP(iSym,iCase) /= NAS) then
    write(u6,'(1x,a,2i4)') 'Resdia_H: case-H block with linearly dependent functions, iSym, iCase =',iSym,iCase
    call AbEnd()
  end if
  call mma_allocate(BD,NAS,Label='BD')
  call mma_allocate(ID,NIS,Label='ID')
  JD = IDBMAT(iSym,iCase)
  call DDAFILE(LUSBT,2,BD,NAS,JD)
  call DDAFILE(LUSBT,2,ID,NIS,JD)
  call RHS_RESDIA(NAS,jHi-jLo+1,lg_V,BD,ID(jLo:jHi),DOVL)
  call mma_deallocate(BD)
  call mma_deallocate(ID)

end subroutine Resdia_H

subroutine Crash()
  ! Abort on colossal values (linear dependence thresholds too small).

  write(u6,*) ' Colossal value detected in SIGMA.'
  write(u6,*) ' This implies that the thresholds used for linear'
  write(u6,*) ' dependence removal must be increased.'
  write(u6,*) ' Present values, THRSHN, THRSHS:',THRSHN,THRSHS
  write(u6,*) ' Use keyword THRESHOLD in input to increase these'
  write(u6,*) ' values and then run again.'
  call ABEND()

end subroutine Crash

end module Sigma_Passes
