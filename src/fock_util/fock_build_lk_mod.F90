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
! Copyright (C) Francesco Aquilante                                    *
!               2026, Roland Lindh                                     *
!***********************************************************************

!***********************************************************************
! Module Fock_Build_LK_Mod: the Cholesky/RI LK backend of Fock_Build (module Fock_Builder).
!
!   F(m) = F(m) + sum_i cJ(m,i)*J[D_i] + cK(m,i)*K[D_i]
!
!   J[D](a,b) = sum_J L(ab,J) V(J),  V(J) = sum_cd L(cd,J) D(c,d)       (DAO of D_i)
!   K[D](a,b) = sum_J sum_k L(ak,J) L(bk,J),  L(ak,J) = sum_c L(ac,J) X(c,k)   (D = X X^T)
!
! with the exchange by the local-exchange (LK) algorithm (Aquilante, Pedersen, Lindh,
! J. Chem. Phys. 126, 194106 (2007)); kernels in Cho_LK_Kernels, scatter in Cho_LK_Map.
! This is the former CHO_LK_SCF driver (F. Aquilante), generalised to any number of densities
! and outputs: J is computed for the densities with a nonzero cJ column (in the same pass over
! the vectors, one column of Drs/Frs each), K for those with a nonzero cK column. A K density
! that contributes to one output only gets its factor inside the kernels (as before); otherwise
! K is computed with factor 1 and added to each output with its factor.
! Two-set densities D = X Y^T (Y present, e.g. MCLR's kappa-rotated set; Opt%LKOrbCut) give a
! non-symmetric K, accumulated in square shell-pair blocks and folded into REC outputs, with
! SymK(m) as K + K^T. The cache of the X-half-transformed vectors (Fock_Dens%XVec_Mode, layout in
! module Fock_Builder) is read and written here. Extras: Ext_IntPWXY, Ext_IntJK2 and the active
! group (Ext_FockAct with Ext_Q, Ext_IntTUVX in blocks, Ext_Vec; module Cho_FockAct).
! Scope (checked by Fock_Build): Sym = 1; the vector cache only with nSym = 1.
!***********************************************************************

module Fock_Build_LK_Mod

use Cholesky, only: iBas, iiBstR, IndRed, InfVec, iRS2F, MaxRed, nBas, nBasSh, nDimRS, nnBstR, nnBstRT, nnShl, nnShl_tot, nShell, &
                    nSym, NumCho, NumChT, timings
use Fock_Types, only: DSBA_REC, Ext_FockAct, Ext_IntJK2, Ext_IntPWXY, Ext_IntTUVX, Ext_Q, Ext_Vec, Fock_Dens, Fock_ErrIO, &
                      Fock_ErrMem, Fock_Extra, Fock_Extra_Size, Fock_Extra_Work, Fock_JK2_MemFrac, Fock_nThreads, Fock_OK, &
                      Fock_Opt, XVec_None, XVec_Read, XVec_Store
use Index_Functions, only: iTri, nTri_Elem
use Data_Structures, only: DSBA_Type, G2_Type, NDSBA_Type, SBA_Type, twxy_Type, V1
use Constants, only: Zero, One, Two, Half
use Definitions, only: wp, iwp, u6

implicit none
private

! layout of the header of the vector caches (first word of each item, see module Fock_Builder),
! one layout for both: version, kind (XHdr_XVec: XVec_Lu, X-half-transformed vectors; XHdr_AVec:
! Ext_Vec, active vectors; 0: being written), nSym, nBas(8), NumCho(jSym), nX(8), fingerprint of
! the orbitals: sum(8), sum of squares(8) and position-weighted sum(8); words 1..XHdr_nChk are
! checked by a reader; then the noted flag, JRED1, JRED2; XHdr_Fix fixed words, then (nVec, nVrs)
! per reduced set (XVec only). XHdr_Tol: relative tolerance of the fingerprint (writer and reader
! use the same orbitals of one run, but the reader may rebuild them, e.g. the Cholesky orbitals of
! DI in MCLR, so the last bits need not agree; a real change, other orbitals, is far larger).
integer(kind=iwp), parameter :: XHdr_AVec = 2, XHdr_Fix = 47, XHdr_iBas = 4, XHdr_iCho = 12, XHdr_iKind = 2, XHdr_iNoted = 45, &
                                XHdr_iOrb = 13, XHdr_iRed1 = 46, XHdr_iRed2 = 47, XHdr_iSq = 29, XHdr_iSum = 21, XHdr_iSym = 3, &
                                XHdr_iVer = 1, XHdr_iWgt = 37, XHdr_nChk = 44, XHdr_Ver = 2, XHdr_XVec = 1
real(kind=wp), parameter :: XHdr_Tol = 1.0e-12_wp

public :: Fock_Build_LK

contains

!***********************************************************************
subroutine Fock_Build_LK(rc,Dens,F,cJ,cK,Opt,Ext,SymK)
! LK backend: see the module header. Arguments as for Fock_Build (all checked there):
!   rc      (out)    Fock_OK, or Fock_ErrIO if the Cholesky vectors could not be read
!   Dens    (in)     the densities (DAO for J; X/nX, and Y/YNorm for two sets, for K)
!   F       (inout)  the outputs (TRI, or REC with square exchange), incremented
!   cJ, cK  (in)     coefficients (size(F),size(Dens))
!   Opt     (in)     LK screening (nScreen, dmpk, dFmat, LKExactBound, LKOrbCut), threads, timing
!   Ext     (inout)  optional extras: one Ext_IntPWXY, any number of Ext_IntJK2, one active group
!                    (Ext_FockAct, Ext_Q, Ext_IntTUVX blocks, Ext_Vec); their Res are overwritten
!   SymK    (in)     optional (size(F)): symmetrised exchange K + K^T for output m (REC)
!   rc may also be Fock_ErrMem (the Ext_IntJK2 accumulators do not fit, message on u6)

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
! Copyright (C) Francesco Aquilante                                    *
!***********************************************************************

  use Symmetry_Info, only: Mul
  use Fock_util_global, only: Estimate, Update
  use Cho_FockAct, only: FockAct_Batch, FockAct_G2Off, FockAct_Tra, FockAct_VecIO, VecIO_Read, VecIO_Write
  use Cho_JK2, only: JK2_Acc_Type, JK2_AccJ, JK2_AccK, JK2_Free, JK2_Init, JK2_nPairSym, JK2_RS_Begin, JK2_RS_End, JK2_Tra, &
                     mma_allocate, mma_deallocate
  use Cho_PWXY, only: PWXY_Acc, PWXY_Tra
  use Cho_LK_Map, only: LK_GetShFull, LK_Map_Build, LK_Map_Free, LK_Map_nInt_per_RS, LK_Map_Type
  use Cho_LK_Kernels, only: LK_Act_Tr1, LK_Act_Vecs, LK_Exch_Block, LK_Thr_Size, LK_Work_Block, LK_Work_Check, LK_Work_Init, &
                            LK_Work_Type, mma_allocate, mma_deallocate
  use Cholesky_Structures, only: Allocate_DT, Deallocate_DT, L_Full_Type
# ifdef _MOLCAS_MPP_
  use Para_Info, only: Is_Real_Par, nProcs
# endif
  use BLAS_wrappers, only: dgemm_, dgemv_
  use stdalloc, only: mma_allocate, mma_deallocate, mma_maxDBLE

  integer(kind=iwp), intent(out) :: rc
  type(Fock_Dens), intent(in) :: Dens(:)
  type(DSBA_Type), intent(inout) :: F(:)
  real(kind=wp), intent(in) :: cJ(:,:), cK(:,:)
  type(Fock_Opt), intent(in) :: Opt
  type(Fock_Extra), intent(inout), optional :: Ext(:)
  logical(kind=iwp), intent(in), optional :: SymK(:)
  ! LKW: the state passed to the LK kernels (module Cho_LK_Kernels); Map: the map of the current
  ! reduced set into L_Full (module Cho_LK_Map). iKD, iJD: the K densities (nonzero cK column) and
  ! the J densities (nonzero cJ column); per K density the thresholds tau, thrv, xtau, the factor in
  ! the kernels fXK and the exchange KLT (shell-pair blocked, see the fold at the end); KFold(output,
  ! K density): the factor of the fold. The last index of Ylk, MLk, SumAClk, Indx, InL, MLs, KeepL is
  ! the MO set (one set here). ThrI, ThrR: per-thread scratch of the kernels (one column per thread,
  ! LK_Work_Init). The (pw|xy) extra: iPW its index in Ext (0: none), Scr (wa|xy) of the current
  ! vector symmetry, Laq and Lxy the half and fully transformed active vectors of a batch, nnA the
  ! active pair dimensions. The Ext_IntJK2 extras: iJK their indices in Ext, JKA the accumulators
  ! (module Cho_JK2), Lat the transposed half-transformed vectors of a batch, mJK and mJKrs the memory
  ! per vector and per reduced-set element. The arrays in the target statement are accessed by the
  ! kernels through the pointers in LKW.
  ! Two sets: nSet (2 if a K density has Y, else 1) is the extent of the set index above, xtau2 the
  ! shell-bound thresholds of the Y sets. KSq: the exchange in square shell-pair blocks (REC
  ! outputs); SymKm(m): symmetrised exchange of output m. The vector cache: jDC the K density that
  ! uses it (0: none), XMode its mode, XHdr the header (nXHdr words) of the current vector
  ! symmetry, iAdrH, iAdrRS, iAdr the addresses of the header, the reduced set and the batch,
  ! nPerVec the words per vector, ixh the word of the reduced set in XHdr, ReadInter: this reduced
  ! set is read, XValid, XRecomp, XNoted: header valid, a reduced set recomputed, recompute noted.
  ! The active group (Ext_FockAct): iFA, iQ(1:2) (Ext_Q without/with A2), iTU (Ext_IntTUVX), iVc
  ! (Ext_Vec) their indices in Ext (0: none), Rot: A2 present, VecRead: the A vectors are to be read,
  ! VecReadJ: and they are (header of this vector symmetry valid); AHdr the Ext_Vec header, ARecomp,
  ! ANoted: the A vectors of this vector symmetry recomputed, recompute noted; NeedLF0: L_Full needed
  ! apart from the active group, NeedLF: needed for this vector symmetry;
  ! accumulators JAT (J in TRI), KAct (K, square), QAct(1:2) (Q, Q~; nBas x nA), TUAct (the (tu|v~x)
  ! blocks), FrsA (J of the reduced set); Lpq(1) L(v,b,J) of A, LpqB of A2, Lpq(2), Lpq(3) L(v,w,J)
  ! of A and A2; iASQ, nG2 the offsets and size of G2.
  integer(kind=iwp) :: i, ia, iab, iabg, iAdr, iAdrH, iAdrRS, iag, iaSh, iASQ(8,8,8), ib, iBatch, ibg, ibSh, iD, iE, iFA, ik, &
                       iLoc, ioffa, iOffAB, ioffb, iP0(8), iPW, iQ(2), irc, ired1, IREDC, iS, iShp, iSwap, ISYM, iSyma, iTU, iVc, &
                       IVEC2, iVrs, iX, ixh, jDC, jDen, jK, jK_a, JNUM, JNUM_Alloc, JRED, JRED1, JRED2, jrs, jSym, jvc, JVEC, k, &
                       krs, kscreen, kSym, l, LFULL(2), LKsh, LKshp, LREAD, lSym, LWORK, m, mAct, MaxB, MaxRedT, MaxVecPerBatch, &
                       mJK, mJKrs, mLd, Mmax, mrs, mTvec, MUSED, MxBasSh, myJRED2, nBatch, nG2, nJD, nJK, nKD, nKSym(8), nnA(8,8), &
                       nNeed, nnO, nnOD, nOMax, nOut, nPA, nPerVec, nRes, nRS, nSet, nThr, NumCV, NUMV, NumVT, nVec, nVrs, nXHdr, &
                       XMode
  real(kind=wp) :: Fact, fcorr, fK, LKThr, mydmpk, SKsh, tact(2), talloc(2), TCA1, TCA2, TCC1, TCC2, TCI1, TCI2, TCO1, TCO2, &
                   tcoul(2), TCR1, TCR2, TCS1, TCS2, TCX1, TCX2, texch(2), tgsf(2), tintg(2), tjk(2), tmotr(2), torb(2), TOTCPU, &
                   TOTCPU1, TOTCPU2, TOTWALL, TOTWALL1, TOTWALL2, tread(2), tscrn(2), TWA1, TWA2, TWC1, TWC2, TWI1, TWI2, TWO1, &
                   TWO2, TWR1, TWR2, TWS1, TWS2, TWX1, TWX2
  logical(kind=iwp) :: ANoted, ARecomp, DoScreen, DoTraInt, Full, KSq, NeedLF, NeedLF0, ReadInter, Rot, Skip, VecRead, VecReadJ, &
                       XNoted, XRecomp, XValid
  character(len=80) :: Txt
  character(len=50) :: CFmt
  type(NDSBA_type) :: DiaH
  type(L_Full_Type), target :: L_Full
  type(LK_Map_Type) :: Map
  type(LK_Work_Type) :: LKW
  type(SBA_Type) :: Laq, Lat, Lpq(3), LpqB, Lxy
  type(twxy_Type) :: Scr
  type(DSBA_Type) :: JAT, KAct, QAct(2)
  type(G2_Type) :: TUAct
# ifdef _DEBUGPRINT_
  logical(kind=iwp) :: Debug
# endif
# ifdef _MOLCAS_MPP_
  integer(kind=iwp) :: myJRED1, n1, NNBSTMX, ntv0
  real(kind=wp), allocatable :: DiagJ(:)
# endif
  integer(kind=iwp), allocatable :: iJD(:), iJK(:), iKD(:), Indx(:,:,:), iOffLab(:), iShp_rs(:), kOff(:,:), kOffSh(:,:), &
                                    nnBfShp(:,:), nOrb(:,:), ThrI(:,:)
  real(kind=wp), allocatable, target :: LabBig(:)
  real(kind=wp), allocatable :: AbsC(:,:), AHdr(:), CutV(:,:), Diag(:), Drs(:,:), Faa(:,:), FaaB(:,:), Fia(:,:), Frs(:,:), &
                                FrsA(:), fXK(:), KBuf(:,:), KFold(:,:), Lrs(:,:), MLk(:,:,:), MLs(:,:,:), QM(:), SumAClk(:,:,:), &
                                SvShp(:,:), tau(:), ThrR(:,:), thrv(:), tThr(:,:,:), VJ(:), XHdr(:), xtau(:), xtau2(:), Ylk(:,:,:)
  logical(kind=iwp), allocatable :: InL(:,:,:), KeepL(:,:,:), SymKm(:)
  type(V1), allocatable :: LabP(:,:)
  type(DSBA_Type), allocatable :: KLT(:)
  type(JK2_Acc_Type), allocatable, target :: JKA(:)
  target :: AbsC, CutV, Faa, FaaB, Fia, Indx, InL, iOffLab, iShp_rs, KeepL, kOffSh, LabP, MLk, MLs, nnBfShp, SumAClk, SvShp, ThrI, &
    ThrR, tThr, Ylk
  real(kind=wp), parameter :: FactCI = One
  character(len=*), parameter :: SECNAM = 'Fock_Build_LK'
  integer(kind=iwp), external :: Cho_LK_MaxVecPerBatch
  real(kind=wp), external :: Cho_LK_ScreeningThreshold

# include "warnings.h"

  !***********************************************************************
# ifdef _DEBUGPRINT_
  Debug = .false. ! to avoid double printing in SCF-debug
# endif

  IREDC = -1 ! unknown reduced set

  iLoc = 3 ! use scratch location in reduced index arrays

  ! K and J densities, and the factors: a K density feeding a single output gets its factor
  ! inside the kernels (fXK) and is folded with 1, otherwise fXK = 1 and the fold has the factor
  nOut = size(F,kind=iwp)
  iPW = 0
  if (present(Ext)) then
    do i=1,size(Ext,kind=iwp)
      if (Ext(i)%Kind == Ext_IntPWXY) iPW = i
    end do
  end if
  if (iPW > 0) call set_nnA(nSym,Ext(iPW)%nA,nnA)
  nJK = 0
  if (present(Ext)) nJK = count(Ext(:)%Kind == Ext_IntJK2,kind=iwp)
  call mma_allocate(iJK,max(nJK,1),Label='iJK')
  call mma_allocate(JKA,max(nJK,1),Label='JKA')
  tjk(:) = Zero ! time for the Ext_IntJK2 integrals
  if (nJK > 0) then
    nJK = 0
    do i=1,size(Ext,kind=iwp)
      if (Ext(i)%Kind == Ext_IntJK2) then
        nJK = nJK+1
        iJK(nJK) = i
      end if
    end do
    ! memory check (the rule of Fock_Builder): Res + accumulators of all JK2 extras at most
    ! Fock_JK2_MemFrac of the free memory before Res was allocated (the accumulators are held over
    ! the whole pass, the rest is for the vectors)
    nNeed = 0
    nRes = 0
    do iX=1,nJK
      nNeed = nNeed+Fock_Extra_Work(Ext(iJK(iX)),nBas)
      nRes = nRes+Fock_Extra_Size(Ext(iJK(iX)))
    end do
    call mma_maxDBLE(LWORK)
    if (real(nNeed+nRes,kind=wp) > Fock_JK2_MemFrac*real(LWORK+nRes,kind=wp)) then
      write(u6,*) SECNAM//': not enough memory for the Ext_IntJK2 results and accumulators'
      write(u6,*) ' needed (words) = ',nNeed+nRes,', free (incl. Res) = ',LWORK+nRes,', allowed fraction = ',Fock_JK2_MemFrac
      write(u6,*) ' Pass fewer pairs per call (the u range, Ext%iU0 / nA) or increase MOLCAS_MEM.'
      rc = Fock_ErrMem
      call mma_deallocate(iJK)
      call mma_deallocate(JKA)
      return
    end if
    do iX=1,nJK
      call JK2_Init(JKA(iX),nSym,Ext(iJK(iX))%Pairs,Ext(iJK(iX))%nA,Ext(iJK(iX))%iU0,nBas)
    end do
  end if
  iP0(:) = 0 ! P holds only the orbitals p (no columns to skip)
  tintg(:) = Zero ! time for the (pw|xy) integrals
  nKD = count([(any(cK(:,i) /= Zero),i=1,size(Dens,kind=iwp))],kind=iwp)
  nJD = count([(any(cJ(:,i) /= Zero),i=1,size(Dens,kind=iwp))],kind=iwp)
  call mma_allocate(iKD,max(nKD,1),Label='iKD')
  call mma_allocate(iJD,max(nJD,1),Label='iJD')
  nKD = 0
  nJD = 0
  do i=1,size(Dens,kind=iwp)
    if (any(cK(:,i) /= Zero)) then
      nKD = nKD+1
      iKD(nKD) = i
    end if
    if (any(cJ(:,i) /= Zero)) then
      nJD = nJD+1
      iJD(nJD) = i
    end if
  end do
  call mma_allocate(fXK,max(nKD,1),Label='fXK')
  call mma_allocate(KFold,nOut,max(nKD,1),Label='KFold')
  KFold(:,:) = Zero
  do jDen=1,nKD
    if (count(cK(:,iKD(jDen)) /= Zero,kind=iwp) == 1) then
      m = maxloc(abs(cK(:,iKD(jDen))),1)
      fXK(jDen) = cK(m,iKD(jDen))
      KFold(m,jDen) = One
    else
      fXK(jDen) = One
      KFold(:,jDen) = cK(:,iKD(jDen))
    end if
  end do
  ! two sets, square exchange (REC outputs; all exchange outputs alike, checked by Fock_Build),
  ! symmetrised outputs, and the density with the vector cache
  nSet = 1
  jDC = 0
  XMode = XVec_None
  do jDen=1,nKD
    if (associated(Dens(iKD(jDen))%Y)) nSet = 2
    if (Dens(iKD(jDen))%XVec_Mode /= XVec_None) then
      jDC = jDen
      XMode = Dens(iKD(jDen))%XVec_Mode
    end if
  end do
  KSq = .false.
  do m=1,nOut
    if (any(cK(m,:) /= Zero) .and. (F(m)%iCase == DSBA_REC)) KSq = .true.
  end do
  call mma_allocate(SymKm,max(nOut,1),Label='SymKm')
  SymKm(:) = .false.
  if (present(SymK)) SymKm(1:nOut) = SymK(1:nOut)

  ! the active group: Ext_FockAct and the Ext_Q, Ext_IntTUVX, Ext_Vec computed with it
  iFA = 0
  iQ(:) = 0
  iTU = 0
  iVc = 0
  if (present(Ext)) then
    do i=1,size(Ext,kind=iwp)
      select case (Ext(i)%Kind)
        case (Ext_FockAct)
          iFA = i
        case (Ext_Q)
          if (associated(Ext(i)%A2)) then
            iQ(2) = i
          else
            iQ(1) = i
          end if
        case (Ext_IntTUVX)
          iTU = i
        case (Ext_Vec)
          iVc = i
      end select
    end do
  end if
  tact(:) = Zero ! time for the active group
  Rot = .false.
  VecRead = .false.
  if (iFA > 0) then
    Rot = associated(Ext(iFA)%A2)
    if (iVc > 0) VecRead = Ext(iVc)%Vec_Mode == XVec_Read
    call FockAct_G2Off(nSym,Ext(iFA)%nA,iASQ,nG2)
    if (size(Ext(iFA)%G2,kind=iwp) /= nG2) then
      write(Txt,'(A,I0,A,I0)') 'expected ',nG2,', got ',size(Ext(iFA)%G2,kind=iwp)
      call SysAbendMsg(SECNAM,'Ext_FockAct: size(G2) does not match the active orbitals',Txt)
    end if
    ! accumulators over the whole pass (zeroed): J (TRI, reduced sets added), K (square), Q, Q~,
    ! the (tu|v~x) blocks
    call Allocate_DT(JAT,nBas,nBas,nSym,aCase='TRI',Label='JAT')
    call Allocate_DT(KAct,nBas,nBas,nSym,Label='KAct')
    call Allocate_DT(QAct(1),nBas,Ext(iFA)%nA,nSym,Label='QAct1')
    call Allocate_DT(QAct(2),nBas,Ext(iFA)%nA,nSym,Label='QAct2')
    if (iTU > 0) call Allocate_DT(TUAct,Ext(iFA)%nA,nSym,1)
    JAT%A0(:) = Zero
    KAct%A0(:) = Zero
    QAct(1)%A0(:) = Zero
    QAct(2)%A0(:) = Zero
    if (iTU > 0) TUAct%A0(:) = Zero
  end if

  ! L_Full (and the map, the scatter LK_GetShFull) is needed by the exchange, the (pw|xy) and JK2
  ! extras and the active group unless it reads its only set from Ext_Vec (decided per vector
  ! symmetry from the Ext_Vec header, NeedLF)
  NeedLF0 = (nKD > 0) .or. (iPW > 0) .or. (nJK > 0)
  NeedLF = NeedLF0

  call mma_allocate(nOrb,8,max(nKD,1),Label='nOrb')
  call mma_allocate(kOff,8,max(nKD,1),Label='kOff')
  nOrb(:,:) = 0
  kOff(:,:) = 0
  call mma_allocate(tau,max(nKD,1),Label='tau')
  call mma_allocate(xtau,max(nKD,1),Label='xtau')
  call mma_allocate(thrv,max(nKD,1),Label='thrv')

  call CWTIME(TOTCPU1,TOTWALL1) !start clock for total time

  ! 1 --> CPU   2 --> Wall
  tread(:) = zero ! time read/transform vectors
  tcoul(:) = zero ! time for computing Coulomb
  texch(:) = zero ! time for computing Exchange
  tmotr(:) = zero ! time for the half-transf of vectors
  tscrn(:) = zero ! time for screening overhead
  tgsf(:) = zero  ! time in CHO_getShFull (included in exchange)
  talloc(:) = zero ! time for allocating L_Full and Lab
  torb(:) = zero  ! time of the (threaded) loop over orbitals

  ! ==================================================================

  ! Various offsets
  ! ----------------
  MaxB = nBas(1)
  do ISYM=2,NSYM
    MaxB = max(MaxB,nBas(iSym))
  end do

  !*************************************************
  nnO = 0
  do jDen=1,nKD

    do ISYM=1,NSYM

      nOrb(iSym,jDen) = Dens(iKD(jDen))%nX(iSym)

      kOff(iSym,jDen) = nnO

      nnO = nnO+nOrb(iSym,jDen)

    end do

  end do

  ! Define max number of vectors to be treated in core at once

  MaxVecPerBatch = Cho_LK_MaxVecPerBatch()

  ! Define the basic screening threshold

  LKThr = Cho_LK_ScreeningThreshold(Opt%dFmat)

  ! Adjust the damping according to the Abs(Max offDiag FMOmat)
  !tbp, may 2013: adjustment moved to Cho_LK_ScreeningThreshold
  fcorr = Opt%dmpk
  !tbp if (dFmat > zero) then
  !tbp   if (dFmat < 1.0e3_wp*LKThr) then
  !tbp     fcorr = dmpk*1.0e-2_wp
  !tbp   end if
  !tbp   if (dFmat <= LKThr) fcorr = fcorr*1.0e-2_wp
  !tbp end if

  ! screening thresholds of each K density, from its number of orbitals
  do jDen=1,nKD
    tau(jDen) = (LKThr/max(1,sum(nOrb(1:nSym,jDen))))*fcorr
  end do

  MaxRedT = MaxRed
  call GAIGOP_SCAL(MaxRedT,'+')
  if (Estimate) then
    do i=1,nKD
      tau(i) = tau(i)/MaxRedT
    end do
  end if

  ! threshold of the non-exact shell bound (Opt%LKExactBound = .false.)
  xtau(1:nKD) = sqrt(tau(1:nKD))

  ! Vector MO transformation screening thresholds
  NumVT = NumChT
  call GAIGOP_SCAL(NumVT,'+')
  do jDen=1,nKD
    thrv(jDen) = (sqrt(LKThr/(max(1,sum(nOrb(1:nSym,jDen)))*NumVT)))*fcorr
  end do

  ! Opt%LKOrbCut: the thresholds of the per-orbital cut (module Fock_Builder), with the size YNorm
  ! of the generator of Y; thrv is not used (the vector cut is per orbital and set, LK_ThrV)
  call mma_allocate(xtau2,max(nKD,1),Label='xtau2')
  xtau2(:) = Zero
  if (Opt%LKOrbCut) then
    do jDen=1,nKD
      iD = iKD(jDen)
      nnOD = max(1,sum(nOrb(1:nSym,jDen)))
      mydmpk = fcorr
      xtau(jDen) = sqrt((LKThr/nnOD)*mydmpk)
      xtau2(jDen) = xtau(jDen)
      if (associated(Dens(iD)%Y)) then
        xtau2(jDen) = sqrt((LKThr/nnOD)*mydmpk)*Dens(iD)%YNorm
        mydmpk = min(Dens(iD)%YNorm,mydmpk)
      end if
      tau(jDen) = (LKThr/nnOD)*mydmpk
      if (Estimate) then
        xtau(jDen) = xtau(jDen)/sqrt(real(MaxRedT,kind=wp))
        if (associated(Dens(iD)%Y)) xtau2(jDen) = xtau2(jDen)/sqrt(real(MaxRedT,kind=wp))
        tau(jDen) = tau(jDen)/MaxRedT
      end if
      thrv(jDen) = Zero
    end do
  end if

  call mma_allocate(DIAG,NNBSTRT(1),Label='DIAG')
  DIAG(:) = Zero

# ifdef _MOLCAS_MPP_
  if ((nProcs > 1) .and. Update .and. Is_Real_Par()) then
    NNBSTMX = 0
    do i=1,nSym
      NNBSTMX = max(NNBSTMX,NNBSTR(i,1))
    end do
    call mma_allocate(DiagJ,NNBSTMX,Label='DiagJ')
    DiagJ(:) = Zero
  end if
# endif

  ! *************** Read the diagonal integrals (stored as 1st red set)
  if (Update) call CHO_IODIAG(DIAG,2) ! 2 means "read"

  ! allocate memory for sqrt(D(a,b)) stored in full (squared) dim
  call Allocate_DT(DiaH,nBas,nBas,nSym)
  DiaH%A0(:) = Zero

  ! number of threads for the loop over orbitals
  nThr = Opt%nThr
  if (nThr < 1) nThr = Fock_nThreads()

  ! allocate memory for the abs(C(l)[k]) (one per thread)
  call mma_allocate(AbsC,[1,MaxB],[0,nThr-1],Label='AbsC')

  ! allocate memory for the Y(l)[k] vectors
  call mma_allocate(Ylk,MaxB,nnO,nSet,Label='Ylk')

  ! allocate memory for the ML[k] list of largest elements in significant shells
  call mma_allocate(MLk,nShell,nnO,nSet,Label='MLk')

  ! allocate memory for the list of  S:= sum_l abs(C(l)[k]) for each shell
  call mma_allocate(SumAClk,nShell,nnO,nSet,Label='SumAClk')

  ! allocate memory for the Index array
  call mma_allocate(Indx,[0,nShell],[1,nnO],[1,nSet],Label='Indx')

  ! allocate memory for kOffSh
  call mma_allocate(kOffSh,nShell,nSym,Label='kOffSh')

  ! allocate memory for nnBfShp (square exchange: all shell pairs)
  if (KSq) then
    call mma_allocate(nnBfShp,nShell**2,nSym,Label='nnBfShp')
  else
    call mma_allocate(nnBfShp,nnShl_tot,nSym,Label='nnBfShp')
  end if

  ! allocate memory for iShp_rs
  call mma_allocate(iShp_rs,nnShl_tot,Label='iShp_rs')

  ! allocate memory for the shell-pair Frobenius norm of the vectors
  call mma_allocate(SvShp,nnShl,2,Label='SvShp')

  ! *** Compute Shell Offsets ( MOs and transformed vectors)

  MxBasSh = 0

  do iSyma=1,nSym

    LKsh = 0

    do iaSh=1,nShell ! kOffSh(iSh,iSym)

      kOffSh(iaSh,iSyma) = LKsh

      LKsh = LKsh+nBasSh(iSyma,iaSh)

      MxBasSh = max(MxBasSh,nBasSh(iSyma,iaSh))

    end do

  end do

  ! allocate memory for the Diagonal of the Fock matrix
  call mma_allocate(Fia,[1,MxBasSh],[0,nThr-1],Label='Fia')
  call mma_allocate(Faa,[1,nShell],[0,nThr-1],Label='Faa')
  Fia(:,:) = Zero
  Faa(:,:) = Zero

  ! *** Determine S:= sum_l C(l)[k]^2  in each shell of C(a,k)
  do jDen=1,nKD
    do kSym=1,nSym
      do jK=1,nOrb(kSym,jDen)
        jK_a = jK+kOff(kSym,jDen)

        do iaSh=1,nShell

          SKsh = zero
          iS = kOffSh(iaSh,kSym)+1
          iE = kOffSh(iaSh,kSym)+nBasSh(kSym,iaSh)
          do ik=iS,iE
            SKsh = SKsh+Dens(iKD(jDen))%X%SB(kSym)%A2(ik,jK)**2
          end do

          SumAClk(iaSh,jK_a,1) = SKsh

          ! the same for the second set
          if (associated(Dens(iKD(jDen))%Y)) then
            SKsh = zero
            do ik=iS,iE
              SKsh = SKsh+Dens(iKD(jDen))%Y%SB(kSym)%A2(ik,jK)**2
            end do
            SumAClk(iaSh,jK_a,2) = SKsh
          end if

        end do

      end do
    end do
  end do

  ! *** Compute Shell-pair Offsets in the K-matrix (square: all pairs, nShell*(iaSh-1)+ibSh)

  do iSyma=1,nSym

    LKshp = 0

    do iaSh=1,nShell

      if (KSq) then

        do ibSh=1,nShell

          iShp = nShell*(iaSh-1)+ibSh

          nnBfShp(iShp,iSyma) = LKShp

          LKShp = LKShp+nBasSh(iSyma,iaSh)*nBasSh(iSyma,ibSh)

        end do

      else

        do ibSh=1,iaSh

          iShp = nTri_Elem(iaSh-1)+ibSh

          nnBfShp(iShp,iSyma) = LKShp

          LKShp = LKShp+nBasSh(iSyma,iaSh)*nBasSh(iSyma,ibSh)-(1-min((iaSh-ibSh),1))*nTri_Elem(nBasSh(iSyma,iaSh)-1)

        end do

      end if

    end do

    nKSym(iSyma) = LKShp

  end do

  ! per-thread buffers for the exchange matrix (per-orbital path: lSym < kSym with one set and
  ! triangular exchange; square exchange always takes the batched path) and the timings
  if ((nThr > 1) .and. (.not. KSq)) then
    call mma_allocate(KBuf,[1,maxval(nKSym(1:nSym))],[0,nThr-1],Label='KBuf')
    KBuf(:,:) = Zero
  end if
  JNUM_Alloc = 0
  call mma_allocate(tThr,[1,2],[1,3],[0,nThr-1],Label='tThr')
  tThr(:,:,:) = Zero
  nOMax = maxval(nOrb(1:nSym,1:max(nKD,1)))

  ! exchange of each K density (shell-pair blocked, folded into the outputs at the end)
  if (KSq) then
    call Allocate_DT(KLT,nKD,nBas,nBas,nSym,aCase='REC',Label='KLT')
  else
    call Allocate_DT(KLT,nKD,nBas,nBas,nSym,aCase='TRI',Label='KLT')
  end if
  do jDen=1,nKD
    KLT(jDen)%A0(:) = Zero
  end do
  call mma_allocate(LabP,[1,nShell],[0,max(nOMax,nThr)],Label='LabP')
  call mma_allocate(ThrI,[1,max(nOMax,1)],[0,nThr-1],Label='ThrI')
  call mma_allocate(KeepL,[1,nShell],[0,max(nOMax,nThr)],[1,nSet],Label='KeepL')
  call mma_allocate(InL,[1,nShell],[1,max(nOMax,1)],[1,nSet],Label='InL')
  call mma_allocate(MLs,[1,nShell],[1,max(nOMax,1)],[1,nSet],Label='MLs')
  if (Opt%LKOrbCut) then
    call mma_allocate(CutV,max(nOMax,1),nSet,Label='CutV') ! the per-orbital cut (LK_ThrV)
  else
    call mma_allocate(CutV,1,1,Label='CutV') ! not used (thrv)
  end if
  call mma_allocate(FaaB,[1,nShell],[1,max(nOMax,1)],Label='FaaB')
  call mma_allocate(iOffLab,nShell,Label='iOffLab')

  ! *** Mapping shell pairs from the full to the reduced set

  call Mk_iShp_rs(iShp_rs,nShell)

  ! the vector cache (module Fock_Builder): header buffer
  nXHdr = XHdr_Fix+2*MaxRed
  call mma_allocate(XHdr,nXHdr,Label='XHdr')
  call mma_allocate(AHdr,nXHdr,Label='AHdr')
  XHdr(:) = Zero
  AHdr(:) = Zero
  XNoted = .false.
  ANoted = .false.
  iAdrRS = 0
  ixh = 0
  XValid = .false.

  ! *************** BIG LOOP OVER VECTORS SYMMETRY *******************
  do jSym=1,nSym

    NumCV = NumCho(jSym)
    call GAIGOP_SCAL(NumCV,'max')
    if (NumCV < 1) cycle

    JNUM = 1
    call Allocate_DT(L_Full,nShell,iShp_rs,JNUM,JSYM,nSym,Memory=LFULL)

    ! (pw|xy): (wa|xy) of this vector symmetry, and the memory per vector of Laq and Lxy
    mAct = 0
    if (iPW > 0) then
      call Allocate_DT(Scr,Ext(iPW)%nA,nBas,JSYM,nSym,1)
      do l=1,nSym
        k = Mul(l,JSYM)
        mAct = mAct+Ext(iPW)%nA(k)*nBas(l)
        if (k <= l) mAct = mAct+nnA(k,l)
      end do
    end if

    ! the active group: L(v,b,J) of A and A2 and L(b,v,J)' (FockAct_Batch), L(v,w,J) of A and A2
    ! and two scratch blocks of the same size
    if (iFA > 0) then
      do l=1,nSym
        k = Mul(l,JSYM)
        mAct = mAct+3*Ext(iFA)%nA(k)*nBas(l)+4*Ext(iFA)%nA(k)*Ext(iFA)%nA(l)
      end do
    end if

    ! Ext_IntJK2: Laq, Lat and Lxy per vector; for the pairs with Mul(sym t,sym u) = JSYM (module
    ! Cho_JK2) Jrs per reduced-set element and Ld per vector (the largest pair class, as JK2_RS_Begin
    ! allocates it; JSYM = 1: maxval(nPr))
    mJK = 0
    mJKrs = 0
    do iX=1,nJK
      do l=1,nSym
        k = Mul(l,JSYM)
        mJK = mJK+2*Ext(iJK(iX))%nA(k)*nBas(l)
        if (k == l) then
          mJK = mJK+nTri_Elem(Ext(iJK(iX))%nA(k))
        else if (k < l) then
          mJK = mJK+Ext(iJK(iX))%nA(k)*Ext(iJK(iX))%nA(l)
        end if
      end do
      mJKrs = mJKrs+JK2_nPairSym(JKA(iX),JSYM)
      mLd = 0
      do l=1,nSym
        do k=1,l
          if (Mul(k,l) == JSYM) mLd = max(mLd,JKA(iX)%nPc(k,l))
        end do
      end do
      mJK = mJK+mLd
    end do

    ! ****************     MEMORY MANAGEMENT SECTION    *****************
    ! --------------------------------------------------------------
    ! compute memory needed to store at least 1 vector of JSYM
    ! half-transformed for a given MO-index k  --> La,[k]
    ! --------------------------------------------------------------
    mTvec = 0 ! mem for storing the half-transformed vec

    do l=1,nSym
      k = Mul(l,JSYM)
      Mmax = 0
      do jDen=1,nKD
        Mmax = max(Mmax,nOrb(k,jDen))
      end do
      if (Mmax > 0) mTvec = max(mTvec,nBas(l))
    end do

    mTvec = nSet*max(mTvec,1)*max(nOMax,nThr) ! LabBig: one slot per orbital or thread (and set)
    if (nKD > 0) mTvec = mTvec+2*MxBasSh*nOMax*nThr ! ThrR: LK_Thr_Size words per thread

    ! ------------------------------------------------------------------
    ! ------------------------------------------------------------------

    JRED1 = InfVec(1,2,jSym)            ! red set of the 1st vec
    JRED2 = InfVec(NumCho(jSym),2,jSym) ! red set of the last vec
    myJRED2 = JRED2 ! last red set present on this node
#   ifdef _MOLCAS_MPP_
    myJRED1 = JRED1 ! first red set present on this node
    ntv0 = 0
#   endif

    ! entire red sets range for parallel run
    call GAIGOP_SCAL(JRED1,'min')
    call GAIGOP_SCAL(JRED2,'max')

    ! the cache header of this vector symmetry: filled (store; written after the reduced sets) or
    ! read and checked (read); nPerVec the words of one vector over all orbital symmetries
    XValid = .false.
    XRecomp = .false.
    iAdrRS = nXHdr
    nPerVec = 0
    if (jDC > 0) then
      do kSym=1,nSym
        lSym = Mul(JSYM,kSym)
        if ((nOrb(kSym,jDC) > 0) .and. (nBas(lSym) > 0)) nPerVec = nPerVec+nBas(lSym)*nOrb(kSym,jDC)
      end do
      if (XMode == XVec_Store) then
        ! (invalidate first: a writer that stops before the end leaves no valid header over a
        ! partly overwritten file; the full header is written after the reduced sets)
        XHdr(:) = Zero
        iAdrH = 0
        call DDAFILE(Dens(iKD(jDC))%XVec_Lu(JSym),1,XHdr,nXHdr,iAdrH)
        call XHdr_Fill(XHdr,XHdr_XVec,Dens(iKD(jDC))%X,nOrb(:,jDC),jSym,JRED1,JRED2)
      else if (XMode == XVec_Read) then
        iAdrH = 0
        call DDAFILE(Dens(iKD(jDC))%XVec_Lu(JSym),2,XHdr,nXHdr,iAdrH)
        XValid = XHdr_Check(XHdr,XHdr_XVec,Dens(iKD(jDC))%X,nOrb(:,jDC),jSym,JRED1,JRED2)
      end if
    end if

    ! the Ext_Vec header of this vector symmetry (the same layout, kind XHdr_AVec; no batch
    ! structure: the records are positional per vector): the writer invalidates it first and writes
    ! it after the reduced sets; the reader reads the A vectors only if it is valid, else it
    ! recomputes them from L_Full like the writer did
    VecReadJ = VecRead
    ARecomp = .false.
    if (iVc > 0) then
      iAdrH = 0
      if (Ext(iVc)%Vec_Mode == XVec_Store) then
        AHdr(:) = Zero
        call DDAFILE(Ext(iVc)%Lu(JSym),1,AHdr,nXHdr,iAdrH)
      else
        call DDAFILE(Ext(iVc)%Lu(JSym),2,AHdr,nXHdr,iAdrH)
        VecReadJ = XHdr_Check(AHdr,XHdr_AVec,Ext(iVc)%A,Ext(iVc)%nA,jSym,0,0)
        ARecomp = .not. VecReadJ
      end if
    end if
    NeedLF = NeedLF0 .or. ((iFA > 0) .and. (Rot .or. (.not. VecReadJ)))

    kscreen = 1
    DoScreen = .true.

    do JRED=JRED1,JRED2

      call Cho_X_nVecRS(JRED,JSYM,iVrs,nVrs)

      if (nVrs /= 0) then ! otherwise no vectors in that (jred,jsym)

        if (nVrs < 0) then
          write(u6,*) SECNAM//': Cho_X_nVecRS returned nVrs<0. STOP!'
          write(u6,*) 'nVrs=',nVrs
          call Abend()
        end if

        call Cho_X_SetRed(irc,iLoc,JRED)
        ! set index arrays at iLoc
        if (irc /= 0) then
          write(u6,*) SECNAM//'cho_X_setred non-zero return code.   rc= ',irc
          call Abend()
        end if

        IREDC = JRED

        nRS = nDimRS(JSYM,JRED)

        if (JSYM == 1) then

          call mma_allocate(Drs,nRS,max(nJD,1),Label='Drs')
          call mma_allocate(Frs,nRS,max(nJD,1),Label='Frs')
          Drs(:,:) = Zero
          Frs(:,:) = Zero

        end if

        call mma_maxDBLE(LWORK)

        ! fixed per reduced set: the map of LK_Map_Build (LK_Map_nInt_per_RS integers per element)
        ! and the J accumulators of the Ext_IntJK2 extras; per vector: Lrs, L_Full, the exchange
        ! scratch and the vectors of the extras
        nVec = min((LWORK-LFULL(2)-nRS*(LK_Map_nInt_per_RS+mJKrs))/(nRS+mTvec+LFULL(1)+mAct+mJK),min(nVrs,MaxVecPerBatch))

        if (nVec < 1) then
          write(u6,*) SECNAM//': Insufficient memory for batch'
          write(u6,*) ' LWORK= ',LWORK
          write(u6,*) ' jsym= ',jsym
          write(u6,*) ' min. mem. need= ',nRS+mTvec+LFULL(1)
          write(u6,*) ' nRS = ',nRS
          write(u6,*) ' mTvec = ',mTvec
          write(u6,*) ' LFULL = ',LFULL
          call Quit(_RC_MEMORY_ERROR_)
          nBatch = -9999 ! dummy assignment
        end if

        ! the cache: the writer records the batch structure of this reduced set; the reader reads
        ! it only if its own batch structure is the same (it can differ only if memory is short)
        ReadInter = .false.
        if (jDC > 0) then
          ixh = XHdr_Fix+2*JRED-1
          if (XMode == XVec_Store) then
            XHdr(ixh) = real(nVec,kind=wp)
            XHdr(ixh+1) = real(nVrs,kind=wp)
          end if
          ReadInter = (XMode == XVec_Read) .and. XValid
          if (ReadInter) ReadInter = (nint(XHdr(ixh),kind=iwp) == nVec) .and. (nint(XHdr(ixh+1),kind=iwp) == nVrs)
          if ((XMode == XVec_Read) .and. (.not. ReadInter)) XRecomp = .true.
        end if

        LREAD = nRS*nVec

        call mma_allocate(Lrs,nRS,nVec,Label='Lrs')
        if (iFA > 0) then
          ! the active J of this reduced set (only JSYM = 1 adds to it)
          call mma_allocate(FrsA,nRS,Label='FrsA')
          FrsA(:) = Zero
        end if
        ! the J^tu accumulators of the Ext_IntJK2 extras with pairs of this vector symmetry
        do iX=1,nJK
          if (JK2_nPairSym(JKA(iX),JSYM) > 0) call JK2_RS_Begin(JKA(iX),nRS,nVec,JSYM)
        end do

        if (JSYM == 1) then
          ! Transform the J densities to reduced storage
          do i=1,nJD
            call LK_Full2RS(Dens(iJD(i))%DAO,Drs(:,i),jSym,iLoc)
          end do
        end if

        ! BATCH over the vectors ----------------------------

        nBatch = (nVrs-1)/nVec+1

        do iBatch=1,nBatch

          if (iBatch == nBatch) then
            JNUM = nVrs-nVec*(nBatch-1)
          else
            JNUM = nVec
          end if

          JVEC = nVec*(iBatch-1)+iVrs
          IVEC2 = JVEC-1+JNUM
          iAdr = iAdrRS+nPerVec*(JVEC-iVrs) ! cache address of this batch (advanced per symmetry block)

          call CWTIME(TCR1,TWR1)

          call CHO_VECRD(Lrs,LREAD,JVEC,IVEC2,JSYM,NUMV,IREDC,MUSED)

          if ((NUMV <= 0) .or. (NUMV /= JNUM)) then
            rc = Fock_ErrIO
            return
          end if

          call CWTIME(TCR2,TWR2)
          tread(1) = tread(1)+(TCR2-TCR1)
          tread(2) = tread(2)+(TWR2-TWR1)

          if ((JSYM == 1) .and. (nJD > 0)) then
            ! ************ COULOMB CONTRIBUTION OF EACH J DENSITY  ****************
            !
            ! Contraction with the density matrix
            ! -----------------------------------
            ! V{#J} <- V{#J}  +  sum_rs  L(rs,{#J}) * P(rs)
            !==========================================================

            call CWTIME(TCC1,TWC1)

            call mma_allocate(VJ,JNUM,Label='VJ')

            do i=1,nJD

              call DGEMV_('T',nRS,JNUM,ONE,Lrs,nRS,Drs(:,i),1,ZERO,VJ,1)

              ! FI(rs){#J} <- FI(rs){#J} + FactCI * sum_J L(rs,{#J})*V{#J}
              !===========================================================

              Fact = real(min(jVec-iVrs,1),kind=wp)

              call DGEMV_('N',nRS,JNUM,FactCI,Lrs,nRS,VJ,1,Fact,Frs(:,i),1)

            end do

            call mma_deallocate(VJ)

            call CWTIME(TCC2,TWC2)
            tcoul(1) = tcoul(1)+(TCC2-TCC1)
            tcoul(2) = tcoul(2)+(TWC2-TWC1)

          end if  ! Coulomb contribution

          ! *************** EXCHANGE CONTRIBUTIONS  ***********************

          call CWTIME(TCS1,TWS1)
          ! -----------------------------------------------------------------
          ! Estimate the diagonals :   D(a,b) = sum_J (Lab,J)^2 (only for the exchange)

          if (Estimate .and. (nKD > 0)) then

            DIAG(iiBstR(jSym,1)+1:iiBstR(jSym,1)+NNBSTR(jSym,1)) = Zero

            do krs=1,nRS

              mrs = iiBstR(JSYM,iLoc)+krs
              jrs = IndRed(mrs,iLoc) ! address in 1st red set

              do jvc=1,JNUM

                Diag(jrs) = Diag(jrs)+Lrs(krs,jvc)**2

              end do

            end do

          end if

          call CWTIME(TCS2,TWS2)
          tscrn(1) = tscrn(1)+(TCS2-TCS1)
          tscrn(2) = tscrn(2)+(TWS2-TWS1)

          !                                                              *
          !***************************************************************
          !***************************************************************
          !***************************************************************
          !                                                              *
          ! L_Full and Lab are kept over the batches of this reduced set and only reallocated
          ! when JNUM changes (a fresh allocation of L_Full per batch costs page faults); not at
          ! all if nothing uses L_Full (NeedLF)
          call CWTIME(TCA1,TWA1)
          if (NeedLF .and. (JNUM /= JNUM_Alloc)) then
            if (JNUM_Alloc > 0) then
              call mma_deallocate(LabBig)
              call mma_deallocate(ThrR)
              call LK_Map_Free(Map)
              call Deallocate_DT(L_Full)
            end if
            call Allocate_DT(L_Full,nShell,iShp_rs,JNUM,JSYM,nSym)
            call LK_Map_Build(Map,L_Full,jSym,iLoc,IREDC,iShp_rs,nnShl)
            ! the exchange scratch only if there is an exchange density (counted in mTvec only then;
            ! an extras-only call, e.g. Ext_IntJK2, needs none)
            if (nKD > 0) then
              call mma_allocate(LabBig,nSet*MaxB*JNUM*max(nOMax,nThr),Label='LabBig')
              call mma_allocate(ThrR,[1,LK_Thr_Size(MxBasSh,JNUM,nOMax)],[0,nThr-1],Label='ThrR')
            else
              call mma_allocate(LabBig,1,Label='LabBig')
              call mma_allocate(ThrR,[1,1],[0,nThr-1],Label='ThrR')
            end if
            JNUM_Alloc = JNUM
          end if
          call CWTIME(TCA2,TWA2)
          talloc(1) = talloc(1)+(TCA2-TCA1)
          talloc(2) = talloc(2)+(TWA2-TWA1)

          call CWTIME(TCX1,TWX1)

          ! Reorder vectors to Full-dimensions
          !
          ! Vectors are returned in the storage LaJ,b with the restriction:
          !
          !    Sym(a) >= Sym(b)
          !
          ! and blocked in shell pairs

          ! same as CHO_getShFull(Lrs,lread,JNUM,JSYM,IREDC,L_Full,SvShp,nnShl,iShp_rs,nnShl_tot),
          ! with the target addresses precomputed in LK_Map_Build
          if (NeedLF) call LK_GetShFull(Map,Lrs,JNUM,L_Full,SvShp,nThr)

          call CWTIME(TCX2,TWX2)
          texch(1) = texch(1)+(TCX2-TCX1)
          texch(2) = texch(2)+(TWX2-TWX1)
          tgsf(1) = tgsf(1)+(TCX2-TCX1)
          tgsf(2) = tgsf(2)+(TWX2-TWX1)

          if (DoScreen .and. (nKD > 0)) then

            call CWTIME(TCS1,TWS1)

            ! Compute DH(a,b)=sqrt(D(a,b)) from the updated diagonals.
            !                              Only the symmetry blocks with
            !                              compound symmetry JSYM are computed
            ! ----------------------------------------------------------------
            ired1 = 1 ! location of the 1st red set
            call swap_tosqrt(irc,ired1,NNBSTRT(1),JSYM,DIAH,DIAG)
            if (irc /= 0) then
              write(u6,*) SECNAM//': swap_tosqrt non-zero return code. rc= ',irc
              call Abend()
            end if

            call CWTIME(TCS2,TWS2)
            tscrn(1) = tscrn(1)+(TCS2-TCS1)
            tscrn(2) = tscrn(2)+(TWS2-TWS1)

          end if

          call CWTIME(TCO1,TWO1)

          ! state of the LK kernels for this batch: pointers to the arrays of this routine
          if (nKD > 0) &
            call LK_Work_Init(LKW,JSYM,iLoc,JNUM,MxBasSh,MaxRedT,Opt%LKExactBound,L_Full,LabBig,LabP,AbsC,CutV,Faa,FaaB,Fia,MLk, &
                              MLs,SumAClk,SvShp,tThr,Ylk,Indx,iOffLab,iShp_rs,kOffSh,nnBfShp,InL,KeepL,ThrI,ThrR)

          do jDen=1,nKD

            ! two sets (Y), the per-orbital cut (LKOrbCut), square K (KSq), uncut set-1 vectors (any
            ! cache mode) and the vectors read from the cache (Skip)
            iD = iKD(jDen)
            nnOD = sum(nOrb(1:nSym,jDen))
            Full = Dens(iD)%XVec_Mode /= XVec_None
            Skip = (jDen == jDC) .and. ReadInter

            do kSym=1,nSym

              lSym = Mul(JSYM,kSym)

              if (nOrb(kSym,jDen) < 1) cycle

              ! exchange of this density and symmetry block (module Cho_LK_Kernels)
              if (associated(Dens(iD)%Y)) then
                call LK_Work_Block(LKW,kSym,lSym,kOff(kSym,jDen),nOrb(kSym,jDen),tau(jDen),xtau(jDen),thrv(jDen),fXK(jDen), &
                                   Dens(iD)%X%SB(kSym)%A2,KLT(jDen)%SB(lSym)%A1,DiaH%SB(lSym,kSym)%A2,C2=Dens(iD)%Y%SB(kSym)%A2, &
                                   xtau2=xtau2(jDen),KSq=KSq,nnO=nnOD,NumVT=NumVT,UseCut=Opt%LKOrbCut,SkipSet1=Skip,FullSet1=Full)
                call LK_Work_Check(LKW,Dens(iD)%X%SB(kSym)%A2,KLT(jDen)%SB(lSym)%A1,DiaH%SB(lSym,kSym)%A2, &
                                   C2=Dens(iD)%Y%SB(kSym)%A2)
              else
                call LK_Work_Block(LKW,kSym,lSym,kOff(kSym,jDen),nOrb(kSym,jDen),tau(jDen),xtau(jDen),thrv(jDen),fXK(jDen), &
                                   Dens(iD)%X%SB(kSym)%A2,KLT(jDen)%SB(lSym)%A1,DiaH%SB(lSym,kSym)%A2,KSq=KSq,nnO=nnOD, &
                                   NumVT=NumVT,UseCut=Opt%LKOrbCut,SkipSet1=Skip,FullSet1=Full)
                call LK_Work_Check(LKW,Dens(iD)%X%SB(kSym)%A2,KLT(jDen)%SB(lSym)%A1,DiaH%SB(lSym,kSym)%A2)
              end if
              if ((jDen == jDC) .and. (ReadInter .or. (XMode == XVec_Store))) then
                call LK_Exch_Block(LKW,nKSym(lSym),nThr,DoScreen,KBuf,XLu=Dens(iD)%XVec_Lu(JSym),XRead=ReadInter,iAdr=iAdr)
              else
                call LK_Exch_Block(LKW,nKSym(lSym),nThr,DoScreen,KBuf)
              end if

            end do ! loop over MOs symmetry

          end do ! loop over densities

          call CWTIME(TCO2,TWO2)
          torb(1) = torb(1)+(TCO2-TCO1)
          torb(2) = torb(2)+(TWO2-TWO1)

          !                                                              *
          !***************************************************************
          !***************************************************************
          !***************************************************************
          !                                                              *
          DoScreen = .false. ! avoid redo screening inside batch loop

          ! Diagonals updating. It only makes sense if Opt%nScreen > 0

          if (Update .and. (Opt%nScreen > 0) .and. (nKD > 0)) then

            call CWTIME(TCS1,TWS1)
            ! -----------------------------------------------------------------
            ! update the diagonals :   D(a,b) = D(a,b) - sum_J (Lab,J)^2
            !
            ! subtraction is done in the 1st reduced set
#           ifdef _MOLCAS_MPP_
            if ((nProcs > 1) .and. Is_Real_Par()) then

              do krs=1,nRS

                mrs = iiBstR(JSYM,iLoc)+krs
                jrs = IndRed(mrs,iLoc)-iiBstR(JSYM,1)

                do jvc=1,JNUM

                  DiagJ(jrs) = DiagJ(jrs)+Lrs(krs,jvc)**2
                end do

              end do

            else
#           endif

              do krs=1,nRS

                mrs = iiBstR(JSYM,iLoc)+krs
                jrs = IndRed(mrs,iLoc) ! address in 1st red set

                do jvc=1,JNUM

                  Diag(jrs) = Diag(jrs)-Lrs(krs,jvc)**2
                end do

              end do

#           ifdef _MOLCAS_MPP_
            end if
#           endif

            call CWTIME(TCS2,TWS2)
            tscrn(1) = tscrn(1)+(TCS2-TCS1)
            tscrn(2) = tscrn(2)+(TWS2-TWS1)

          end if

          if (iFA > 0) then
            ! ------------------------------------------------------------------
            ! The active group (exact): L(v,b,J) of A and A2 from L_Full in one pass (LK_Act_Tr1),
            ! those of A stored on or read from Ext_Vec%Lu, L(v,w,J) of both sets (FockAct_Tra),
            ! then the whole active block of the batch in its fixed order (FockAct_Batch: Q~,
            ! (tu|v~w), J, Q, K; module Cho_FockAct)
            ! ------------------------------------------------------------------
            call CWTIME(TCI1,TWI1)
            iSwap = 0
            call Allocate_DT(Lpq(1),Ext(iFA)%nA,nBas,JNUM,JSYM,nSym,iSwap)
            call Allocate_DT(Lpq(2),Ext(iFA)%nA,Ext(iFA)%nA,JNUM,JSYM,nSym,iSwap)
            call Allocate_DT(Lpq(3),Ext(iFA)%nA,Ext(iFA)%nA,JNUM,JSYM,nSym,iSwap)
            if (Rot) then
              call Allocate_DT(LpqB,Ext(iFA)%nA,nBas,JNUM,JSYM,nSym,iSwap)
              call LK_Act_Tr1(Ext(iFA)%A,Ext(iFA)%nA,L_Full,Lpq(1),JSYM,iLoc,JNUM,iShp_rs,kOffSh,nThr,A2=Ext(iFA)%A2,Laq2=LpqB, &
                              DoA=(.not. VecReadJ))
            else
              call LK_Act_Tr1(Ext(iFA)%A,Ext(iFA)%nA,L_Full,Lpq(1),JSYM,iLoc,JNUM,iShp_rs,kOffSh,nThr,DoA=(.not. VecReadJ))
            end if
            ! (an invalid cache is not rewritten by a reader)
            if (iVc > 0) then
              if (VecReadJ) then
                call FockAct_VecIO(VecIO_Read,Ext(iVc)%Lu(JSYM),nXHdr,Lpq(1),JVEC,JSYM,nSym,Ext(iFA)%nA,nBas,JNUM, &
                                   NumCho(JSYM))
              else if (Ext(iVc)%Vec_Mode == XVec_Store) then
                call FockAct_VecIO(VecIO_Write,Ext(iVc)%Lu(JSYM),nXHdr,Lpq(1),JVEC,JSYM,nSym,Ext(iFA)%nA,nBas,JNUM, &
                                   NumCho(JSYM))
              end if
            end if
            if (Rot) call FockAct_Tra(Lpq(1),Ext(iFA)%A2,Lpq(3),JSYM,nSym,Ext(iFA)%nA,nBas,JNUM)
            call FockAct_Tra(Lpq(1),Ext(iFA)%A,Lpq(2),JSYM,nSym,Ext(iFA)%nA,nBas,JNUM)
            ! (the factors of the definition of Ext_FockAct: FactCI = -2, FactXI = 1/2)
            ! (the (tu|v~x) blocks only if an Ext_IntTUVX asks for them)
            if (Rot .and. (iTU > 0)) then
              call FockAct_Batch(Lpq(1),Lpq(2),Ext(iFA)%D,Ext(iFA)%G2,nG2,iASQ,Lrs,nRS,-Two,Half,FrsA,KAct,QAct(1),QAct(2), &
                                 TUVX=TUAct,JSYM=JSYM,nSym=nSym,nAsh=Ext(iFA)%nA,nBas=nBas,JNUM=JNUM,LvbR=LpqB,LvwR=Lpq(3))
            else if (Rot) then
              call FockAct_Batch(Lpq(1),Lpq(2),Ext(iFA)%D,Ext(iFA)%G2,nG2,iASQ,Lrs,nRS,-Two,Half,FrsA,KAct,QAct(1),QAct(2), &
                                 JSYM=JSYM,nSym=nSym,nAsh=Ext(iFA)%nA,nBas=nBas,JNUM=JNUM,LvbR=LpqB,LvwR=Lpq(3))
            else if (iTU > 0) then
              call FockAct_Batch(Lpq(1),Lpq(2),Ext(iFA)%D,Ext(iFA)%G2,nG2,iASQ,Lrs,nRS,-Two,Half,FrsA,KAct,QAct(1),QAct(2), &
                                 TUVX=TUAct,JSYM=JSYM,nSym=nSym,nAsh=Ext(iFA)%nA,nBas=nBas,JNUM=JNUM)
            else
              call FockAct_Batch(Lpq(1),Lpq(2),Ext(iFA)%D,Ext(iFA)%G2,nG2,iASQ,Lrs,nRS,-Two,Half,FrsA,KAct,QAct(1),QAct(2), &
                                 JSYM=JSYM,nSym=nSym,nAsh=Ext(iFA)%nA,nBas=nBas,JNUM=JNUM)
            end if
            call Deallocate_DT(Lpq(3))
            call Deallocate_DT(Lpq(2))
            call Deallocate_DT(Lpq(1))
            if (Rot) call Deallocate_DT(LpqB)
            call CWTIME(TCI2,TWI2)
            tact(1) = tact(1)+(TCI2-TCI1)
            tact(2) = tact(2)+(TWI2-TWI1)
          end if

          if (iPW > 0) then
            ! ------------------------------------------------------------------
            ! (pw|xy) extra: Lvb,J = sum_a C(v,a) Lab,J (from L_Full), Lvw,J = sum_b Lvb,J C(w,b)
            ! (lower triangle for sym(v) = sym(w)), (wa|xy) += sum_J L(wa,J) L(xy,J), and at the
            ! last batch of the last reduced set the transformation to (pw|xy) in Ext%Res
            ! ------------------------------------------------------------------
            call CWTIME(TCI1,TWI1)
            iSwap = 5
            call Allocate_DT(Lxy,Ext(iPW)%nA,Ext(iPW)%nA,JNUM,JSYM,nSym,iSwap)
            iSwap = 0
            call Allocate_DT(Laq,Ext(iPW)%nA,nBas,JNUM,JSYM,nSym,iSwap)
            call LK_Act_Vecs(Ext(iPW)%A,Ext(iPW)%nA,L_Full,Laq,Lxy,JSYM,iLoc,JNUM,iShp_rs,kOffSh,nThr)
            call PWXY_Acc(Scr,Laq,Lxy,JSYM,nSym,JNUM)
            DoTraInt = (JRED == myJRED2) .and. (iBatch == nBatch)
            if (DoTraInt) call PWXY_Tra(Scr,Ext(iPW)%Res,Ext(iPW)%P,iP0,Ext(iPW)%nP,Ext(iPW)%nA,nBas,nSym,JSYM)
            call Deallocate_DT(Lxy)
            call Deallocate_DT(Laq)
            call CWTIME(TCI2,TWI2)
            tintg(1) = tintg(1)+(TCI2-TCI1)
            tintg(2) = tintg(2)+(TWI2-TWI1)
          end if

          do iX=1,nJK
            ! ------------------------------------------------------------------
            ! Ext_IntJK2: the vectors of A from LK_Act_Vecs (the same source as (pw|xy)),
            ! J^tu(rs) += L(rs,J) L(tu,J) (pairs with Mul(sym t,sym u) = JSYM), K^tu(a,b) += L(a u,J) L(b t,J)
            ! (module Cho_JK2)
            ! ------------------------------------------------------------------
            call CWTIME(TCI1,TWI1)
            i = iJK(iX)
            iSwap = 5
            call Allocate_DT(Lxy,Ext(i)%nA,Ext(i)%nA,JNUM,JSYM,nSym,iSwap)
            iSwap = 0
            call Allocate_DT(Laq,Ext(i)%nA,nBas,JNUM,JSYM,nSym,iSwap)
            iSwap = 1
            call Allocate_DT(Lat,Ext(i)%nA,nBas,JNUM,JSYM,nSym,iSwap)
            call LK_Act_Vecs(Ext(i)%A,Ext(i)%nA,L_Full,Laq,Lxy,JSYM,iLoc,JNUM,iShp_rs,kOffSh,nThr,Lat)
            if (JK2_nPairSym(JKA(iX),JSYM) > 0) call JK2_AccJ(JKA(iX),Lrs,Lxy,JNUM,JSYM)
            call JK2_AccK(JKA(iX),Lat,JSYM,JNUM)
            call Deallocate_DT(Lat)
            call Deallocate_DT(Laq)
            call Deallocate_DT(Lxy)
            call CWTIME(TCI2,TWI2)
            tjk(1) = tjk(1)+(TCI2-TCI1)
            tjk(2) = tjk(2)+(TWI2-TWI1)
          end do

        end do ! end batch loop

        if (JNUM_Alloc > 0) then
          call mma_deallocate(LabBig)
          call mma_deallocate(ThrR)
          call LK_Map_Free(Map)
          call Deallocate_DT(L_Full)
          JNUM_Alloc = 0
        end if

        ! J^tu of this reduced set into the AO accumulators of the Ext_IntJK2 extras
        do iX=1,nJK
          if (JK2_nPairSym(JKA(iX),JSYM) > 0) call JK2_RS_End(JKA(iX),iLoc,JSYM)
        end do

        if (JSYM == 1) then
          ! backtransform the Coulomb matrices to full storage, into each output with its factor
          ! (REC outputs: both triangles)
          do i=1,nJD
            do m=1,nOut
              if (cJ(m,iJD(i)) == Zero) cycle
              if (F(m)%iCase == DSBA_REC) then
                call LK_RS2Full_AddSq(F(m),Frs(:,i),cJ(m,iJD(i)),jSym,iLoc)
              else
                call LK_RS2Full_Add(F(m),Frs(:,i),cJ(m,iJD(i)),jSym,iLoc)
              end if
            end do
          end do
          ! the active J of this reduced set
          if (iFA > 0) call LK_RS2Full_Add(JAT,FrsA,One,jSym,iLoc)
        end if
        if (iFA > 0) call mma_deallocate(FrsA)

        ! free memory
        call mma_deallocate(Lrs)

        if (JSYM == 1) then
          call mma_deallocate(Frs)
          call mma_deallocate(Drs)
        end if

        ! the cache address of the next reduced set (from the header's nVrs, i.e. the writer's)
        if (jDC > 0) then
          if (XValid .or. (XMode == XVec_Store)) then
            iAdrRS = iAdrRS+nPerVec*nint(XHdr(ixh+1),kind=iwp)
          else
            iAdrRS = iAdrRS+nPerVec*nVrs
          end if
        end if

      end if

      ! Screening control section
      DoScreen = kscreen == Opt%nScreen

      if (.not. DoScreen) then
        kscreen = kscreen+1
      else
        kscreen = 1
      end if

#     ifdef _MOLCAS_MPP_
      if ((nProcs > 1) .and. Update .and. DoScreen .and. Is_Real_Par()) then
        n1 = nnBSTR(JSYM,1)
        call GADgop(DiagJ,n1,'+')
        Diag(iiBstR(JSYM,1)+1:iiBstR(JSYM,1)+n1) = Diag(iiBstR(JSYM,1)+1:iiBstR(JSYM,1)+n1)-DiagJ(1:n1)
        DiagJ(1:n1) = Zero
      end if
      ! Need to activate the screening to setup the contributing shell
      ! indices the first time the loop is entered .OR. whenever other nodes
      ! have performed screening in the meanwhile
      if ((nProcs > 1) .and. (.not. DoScreen) .and. (nVrs == 0) .and. Is_Real_Par()) then
        ntv0 = ntv0+1
        DoScreen = (JRED < myJRED1) .or. (ntv0 >= Opt%nScreen)
        if (DoScreen) ntv0 = 0
      end if
#     endif

    end do ! loop over red sets

    if (iPW > 0) call Deallocate_DT(Scr)

    ! the cache header: written by the writer; the reader marks the first recompute of the run
    if ((jDC > 0) .and. (XMode == XVec_Store)) then
      iAdrH = 0
      call DDAFILE(Dens(iKD(jDC))%XVec_Lu(JSym),1,XHdr,nXHdr,iAdrH)
    else if (XRecomp) then
      ! (nested: .and. need not short-circuit, and XHdr is not set without the cache. Also for an
      ! invalid header: only the flag word is trusted by later calls)
      if (nint(XHdr(XHdr_iNoted),kind=iwp) == 0) then
        XNoted = .true.
        XHdr(XHdr_iNoted) = One
        iAdrH = 0
        call DDAFILE(Dens(iKD(jDC))%XVec_Lu(JSym),1,XHdr,nXHdr,iAdrH)
      end if
    end if
    ! the Ext_Vec header: the same for the active vectors
    if (iVc > 0) then
      iAdrH = 0
      if (Ext(iVc)%Vec_Mode == XVec_Store) then
        call XHdr_Fill(AHdr,XHdr_AVec,Ext(iVc)%A,Ext(iVc)%nA,jSym,0,0)
        call DDAFILE(Ext(iVc)%Lu(JSym),1,AHdr,nXHdr,iAdrH)
      else if (ARecomp) then
        if (nint(AHdr(XHdr_iNoted),kind=iwp) == 0) then
          ANoted = .true.
          AHdr(XHdr_iNoted) = One
          call DDAFILE(Ext(iVc)%Lu(JSym),1,AHdr,nXHdr,iAdrH)
        end if
      end if
    end if

  end do ! loop over JSYM
  call mma_deallocate(XHdr)
  call mma_deallocate(AHdr)
  if (XMode == XVec_Read) then
    ixh = merge(1,0,XNoted)
    call GAIGOP_SCAL(ixh,'max')
    if (ixh > 0) then
      write(u6,'(1X,A)') SECNAM//': the vector cache does not match this call (batch structure); vectors recomputed'
      call Add_Info('FOCK_XVEC_RECOMPUTE',[One],1,0)
    end if
  end if
  if (VecRead) then
    ixh = merge(1,0,ANoted)
    call GAIGOP_SCAL(ixh,'max')
    if (ixh > 0) then
      write(u6,'(1X,A)') SECNAM//': the active vector cache does not match this call; vectors recomputed'
      call Add_Info('FOCK_AVEC_RECOMPUTE',[One],1,0)
    end if
  end if

  ! Ext_IntJK2: MO transformation into Res; each process has added its own vectors into its
  ! (zeroed) accumulators, so Res is summed over the processes once here
  call CWTIME(TCI1,TWI1)
  do iX=1,nJK
    i = iJK(iX)
    call JK2_Tra(JKA(iX),Ext(i)%P,Ext(i)%iP0,Ext(i)%nP,Ext(i)%Res)
    if (size(Ext(i)%Res,kind=iwp) > 0) call GADGOp(Ext(i)%Res,size(Ext(i)%Res,kind=iwp),'+')
    call JK2_Free(JKA(iX))
  end do
  call mma_deallocate(JKA)
  call mma_deallocate(iJK)
  call CWTIME(TCI2,TWI2)
  tjk(1) = tjk(1)+(TCI2-TCI1)
  tjk(2) = tjk(2)+(TWI2-TWI1)

  ! Fold the exchange of each K density (shell-pair blocked) into the outputs (TRI; square
  ! exchange into REC outputs, LK_Fold_Sq)
  do jDen=1,nKD
    do m=1,nOut
      fK = KFold(m,jDen)
      if (fK == Zero) cycle
      if (KSq) then
        call LK_Fold_Sq(F(m),KLT(jDen),fK,SymKm(m),kOffSh,nnBfShp)
        cycle
      end if

      do iSym=1,nSym

        do iaSh=1,nShell

          ioffa = kOffSh(iaSh,iSym)

          ! ibSh < iaSh
          ! -----------
          do ibSh=1,iaSh-1

            iShp = nTri_Elem(iaSh-1)+ibSh

            iOffAB = nnBfShp(iShp,iSym)

            ioffb = kOffSh(ibSh,iSym)

            do ib=1,nBasSh(iSym,ibSh)

              do ia=1,nBasSh(iSym,iaSh)

                iab = nBasSh(iSym,iaSh)*(ib-1)+ia

                iag = ioffa+ia
                ibg = ioffb+ib

                iabg = iTri(iag,ibg)

                F(m)%SB(iSym)%A1(iabg) = F(m)%SB(iSym)%A1(iabg)+fK*KLT(jDen)%SB(iSym)%A1(iOffAB+iab)

              end do

            end do

          end do

          ! ibSh = iaSh
          ! -----------
          iShp = nTri_Elem(iaSh)

          iOffAB = nnBfShp(iShp,iSym)

          do ib=1,nBasSh(iSym,iaSh)

            do ia=ib,nBasSh(iSym,iaSh)

              iab = nTri_Elem(ia-1)+ib

              iag = ioffa+ia
              ibg = ioffa+ib

              iabg = nTri_Elem(iag-1)+ibg

              F(m)%SB(iSym)%A1(iabg) = F(m)%SB(iSym)%A1(iabg)+fK*KLT(jDen)%SB(iSym)%A1(iOffAB+iab)

            end do

          end do

        end do

      end do

    end do
  end do

  ! the active group: Ext_FockAct F = J + K + K^T (AO, REC), Ext_Q P^T Q (Q~ with A2), the
  ! (tu|v~x) blocks; summed over the processes (each has added its own vectors)
  if (iFA > 0) then
    call CWTIME(TCI1,TWI1)
    iX = 0
    do iSym=1,nSym
      do ib=1,nBas(iSym)
        do ia=1,nBas(iSym)
          Ext(iFA)%Res(iX+nBas(iSym)*(ib-1)+ia) = JAT%SB(iSym)%A1(iTri(ia,ib))+KAct%SB(iSym)%A2(ia,ib)+KAct%SB(iSym)%A2(ib,ia)
        end do
      end do
      iX = iX+nBas(iSym)**2
    end do
    do k=1,2
      i = iQ(k)
      if (i == 0) cycle
      iX = 0
      do iSym=1,nSym
        ! (P by the exact section of its columns, the result through an allocatable: elements of pointer
        ! arrays are not sequence associated)
        nPA = Ext(i)%nP(iSym)*Ext(iFA)%nA(iSym)
        if (nPA*nBas(iSym) > 0) then
          call mma_allocate(QM,nPA,Label='QM')
          call DGEMM_('T','N',Ext(i)%nP(iSym),Ext(iFA)%nA(iSym),nBas(iSym),One, &
                      Ext(i)%P%SB(iSym)%A2(:,Ext(i)%iP0(iSym)+1:Ext(i)%iP0(iSym)+Ext(i)%nP(iSym)),nBas(iSym),QAct(k)%SB(iSym)%A2, &
                      nBas(iSym),Zero,QM,Ext(i)%nP(iSym))
          Ext(i)%Res(iX+1:iX+nPA) = QM(:)
          call mma_deallocate(QM)
        end if
        iX = iX+nPA
      end do
    end do
    if (iTU > 0) Ext(iTU)%Res(:) = TUAct%A0(:)
    if (size(Ext(iFA)%Res,kind=iwp) > 0) call GADGOp(Ext(iFA)%Res,size(Ext(iFA)%Res,kind=iwp),'+')
    do k=1,2
      i = iQ(k)
      if (i == 0) cycle
      if (size(Ext(i)%Res,kind=iwp) > 0) call GADGOp(Ext(i)%Res,size(Ext(i)%Res,kind=iwp),'+')
    end do
    if (iTU > 0) then
      if (size(Ext(iTU)%Res,kind=iwp) > 0) call GADGOp(Ext(iTU)%Res,size(Ext(iTU)%Res,kind=iwp),'+')
    end if
    if (iTU > 0) call Deallocate_DT(TUAct)
    call Deallocate_DT(QAct(2))
    call Deallocate_DT(QAct(1))
    call Deallocate_DT(KAct)
    call Deallocate_DT(JAT)
    call CWTIME(TCI2,TWI2)
    tact(1) = tact(1)+(TCI2-TCI1)
    tact(2) = tact(2)+(TWI2-TWI1)
  end if

  call Deallocate_DT(KLT)
  call mma_deallocate(SymKm)
  call mma_deallocate(xtau2)
  call mma_deallocate(thrv)
  call mma_deallocate(xtau)
  call mma_deallocate(tau)
  call mma_deallocate(kOff)
  call mma_deallocate(nOrb)
  call mma_deallocate(KFold)
  call mma_deallocate(fXK)
  call mma_deallocate(iJD)
  call mma_deallocate(iKD)
  call mma_deallocate(Fia)
  call mma_deallocate(Faa)
  if ((nThr > 1) .and. (.not. KSq)) call mma_deallocate(KBuf)
  tscrn(:) = tscrn(:)+sum(tThr(:,1,:),dim=2)
  tmotr(:) = tmotr(:)+sum(tThr(:,2,:),dim=2)
  texch(:) = texch(:)+sum(tThr(:,3,:),dim=2)
  call mma_deallocate(tThr)
  call mma_deallocate(LabP)
  call mma_deallocate(ThrI)
  call mma_deallocate(CutV)
  call mma_deallocate(KeepL)
  call mma_deallocate(InL)
  call mma_deallocate(MLs)
  call mma_deallocate(FaaB)
  call mma_deallocate(iOffLab)
  call mma_deallocate(SvShp)
  call mma_deallocate(iShp_rs)
  call mma_deallocate(nnBfShp)
  call mma_deallocate(kOffSh)
  call mma_deallocate(Indx)
  call mma_deallocate(SumAClk)
  call mma_deallocate(MLk)
  call mma_deallocate(Ylk)
  call mma_deallocate(AbsC)
  call Deallocate_DT(DiaH)
# ifdef _MOLCAS_MPP_
  if ((nProcs > 1) .and. Update .and. Is_Real_Par()) call mma_deallocate(DiagJ)
# endif
  call mma_deallocate(Diag)

  call CWTIME(TOTCPU2,TOTWALL2)
  TOTCPU = TOTCPU2-TOTCPU1
  TOTWALL = TOTWALL2-TOTWALL1

  ! Write out timing information
  if (timings .or. Opt%Timing) then

    CFmt = '(2x,A)'
    write(u6,*)
    write(u6,CFmt) 'Cholesky LK timing from '//SECNAM
    write(u6,CFmt) '------------------------------------'
    write(u6,*)
    write(u6,CFmt) '- - - - - - - - - - - - - - - - - - - - - - - - -'
    write(u6,CFmt) 'Fock matrix construction        CPU       WALL'
    write(u6,CFmt) '- - - - - - - - - - - - - - - - - - - - - - - - -'

    write(u6,'(2x,A26,2f10.2)') 'READ VECTORS                              ',tread(1),tread(2)
    write(u6,'(2x,A26,2f10.2)') 'COULOMB                                   ',tcoul(1),tcoul(2)
    write(u6,'(2x,A26,2f10.2)') 'SCREENING OVERHEAD                        ',tscrn(1),tscrn(2)
    write(u6,'(2x,A26,2f10.2)') 'MO HALF-TRANSFORM VECTORS                 ',tmotr(1),tmotr(2)
    write(u6,'(2x,A26,2f10.2)') 'EXCHANGE                                  ',texch(1),texch(2)
    write(u6,'(2x,A26,2f10.2)') '  of which CHO_getShFull                  ',tgsf(1),tgsf(2)
    write(u6,'(2x,A26,2f10.2)') 'LOOP OVER ORBITALS (elapsed)              ',torb(1),torb(2)
    write(u6,'(2x,A26,2f10.2)') 'ALLOCATE L_FULL, LAB                      ',talloc(1),talloc(2)
    write(u6,'(2x,A,I4)') 'Threads in loop over orbitals: ',nThr
    if (iPW > 0) write(u6,'(2x,A26,2f10.2)') '(PW|XY) INTEGRALS                         ',tintg(1),tintg(2)
    if (nJK > 0) write(u6,'(2x,A26,2f10.2)') '(PQ|TU), (PT|QU) INTEGRALS                ',tjk(1),tjk(2)
    if (iFA > 0) write(u6,'(2x,A26,2f10.2)') 'ACTIVE FOCK, Q, (TU|VX)                   ',tact(1),tact(2)
    write(u6,*)
    write(u6,'(2x,A26,2f10.2)') 'TOTAL                                     ',TOTCPU,TOTWALL
    write(u6,CFmt) '- - - - - - - - - - - - - - - - - - - - - - - - -'
    write(u6,*)

  end if

  ! Print the Fock-matrix
# ifdef _DEBUGPRINT_
  if (Debug) then ! to avoid double printing in SCF-debug

    write(u6,'(6X,A)') 'TEST PRINT FROM '//SECNAM
    write(u6,'(6X,A)')
    write(u6,'(6X,A)') '***** FOCK MATRIX AO-BASIS *****'
    do m=1,nOut
      write(u6,'(6X,A,I3)') '******** OUTPUT ',m
      do ISYM=1,NSYM
        if (NBAS(ISYM) > 0) then
          write(u6,'(6X,A)')
          write(u6,'(6X,A,I2)') 'SYMMETRY SPECIES: ',ISYM
          call TRIPRT('','',F(m)%SB(iSym)%A1,NBAS(ISYM))
        end if
      end do
    end do

  end if
# endif

  rc = Fock_OK

end subroutine Fock_Build_LK

!***********************************************************************
subroutine LK_Full2RS(XLT,Xab,jSym,iLoc)
! Gather of the totally symmetric matrix XLT into the reduced set at iLoc: Xab(jRab) = XLT(ab)
! for the element jRab = (a,b) of the reduced set (as swap_full2rs). TRI storage has the
! off-diagonal elements doubled; from REC storage (a non-symmetric density, J sees only its
! symmetric part) Xab = XLT(a,b)+XLT(b,a) for a /= b, the same doubling.
!   XLT (in)  matrix in TRI or REC storage; Xab (out) size nnBstR(jSym,iLoc); jSym = 1, iLoc (in)

  type(DSBA_Type), intent(in) :: XLT
  real(kind=wp), intent(out) :: Xab(:)
  integer(kind=iwp), intent(in) :: jSym, iLoc
  integer(kind=iwp) :: iab, iag, ias, ibg, ibs, iRab, iSyma, jRab, kRab
  integer(kind=iwp), external :: cho_isao

  do jRab=1,nnBstR(jSym,iLoc)
    kRab = iiBstr(jSym,iLoc)+jRab
    iRab = IndRed(kRab,iLoc)
    iag = iRS2F(1,iRab) ! global address
    ibg = iRS2F(2,iRab)
    iSyma = cho_isao(iag) ! symmetry block; Sym(b) = Sym(a)
    ias = iag-iBas(iSyma) ! address within that symmetry block
    ibs = ibg-iBas(iSyma)
    if (XLT%iCase == DSBA_REC) then
      Xab(jRab) = XLT%SB(iSyma)%A2(ias,ibs)
      if (ias /= ibs) Xab(jRab) = Xab(jRab)+XLT%SB(iSyma)%A2(ibs,ias)
    else
      iab = iTri(ias,ibs)
      Xab(jRab) = XLT%SB(iSyma)%A1(iab)
    end if
  end do

end subroutine LK_Full2RS

!***********************************************************************
subroutine LK_RS2Full_Add(XLT,Xab,Fact,jSym,iLoc)
! Scatter-add of the reduced-set vector Xab (reduced set at iLoc) into the totally symmetric
! matrix XLT (TRI storage): XLT(ab) = XLT(ab) + Fact*Xab(jRab) (as swap_rs2full with add).
!   XLT (inout) matrix in TRI storage; Xab (in) size nnBstR(jSym,iLoc); Fact, jSym = 1, iLoc (in)

  type(DSBA_Type), intent(inout) :: XLT
  real(kind=wp), intent(in) :: Xab(:), Fact
  integer(kind=iwp), intent(in) :: jSym, iLoc
  integer(kind=iwp) :: iab, iag, ias, ibg, ibs, iRab, iSyma, jRab, kRab
  integer(kind=iwp), external :: cho_isao

  do jRab=1,nnBstR(jSym,iLoc)
    kRab = iiBstr(jSym,iLoc)+jRab
    iRab = IndRed(kRab,iLoc)
    iag = iRS2F(1,iRab) ! global address
    ibg = iRS2F(2,iRab)
    iSyma = cho_isao(iag) ! symmetry block; Sym(b) = Sym(a)
    ias = iag-iBas(iSyma) ! address within that symmetry block
    ibs = ibg-iBas(iSyma)
    iab = iTri(ias,ibs)
    XLT%SB(iSyma)%A1(iab) = XLT%SB(iSyma)%A1(iab)+Fact*Xab(jRab)
  end do

end subroutine LK_RS2Full_Add

!***********************************************************************
subroutine LK_RS2Full_AddSq(XSq,Xab,Fact,jSym,iLoc)
! As LK_RS2Full_Add, into the totally symmetric matrix XSq in REC (square) storage: both
! XSq(a,b) and XSq(b,a) get Fact*Xab(jRab) (the diagonal once).
!   XSq (inout) matrix in REC storage; Xab (in) size nnBstR(jSym,iLoc); Fact, jSym = 1, iLoc (in)

  type(DSBA_Type), intent(inout) :: XSq
  real(kind=wp), intent(in) :: Xab(:), Fact
  integer(kind=iwp), intent(in) :: jSym, iLoc
  integer(kind=iwp) :: iag, ias, ibg, ibs, iRab, iSyma, jRab, kRab
  integer(kind=iwp), external :: cho_isao

  do jRab=1,nnBstR(jSym,iLoc)
    kRab = iiBstr(jSym,iLoc)+jRab
    iRab = IndRed(kRab,iLoc)
    iag = iRS2F(1,iRab) ! global address
    ibg = iRS2F(2,iRab)
    iSyma = cho_isao(iag) ! symmetry block; Sym(b) = Sym(a)
    ias = iag-iBas(iSyma) ! address within that symmetry block
    ibs = ibg-iBas(iSyma)
    XSq%SB(iSyma)%A2(ias,ibs) = XSq%SB(iSyma)%A2(ias,ibs)+Fact*Xab(jRab)
    if (ias /= ibs) XSq%SB(iSyma)%A2(ibs,ias) = XSq%SB(iSyma)%A2(ibs,ias)+Fact*Xab(jRab)
  end do

end subroutine LK_RS2Full_AddSq

!***********************************************************************
subroutine LK_Fold_Sq(F,K,fK,SymK,kOffSh,nnBfShp)
! Adds the exchange K, accumulated in square shell-pair blocks (block (iaSh,ibSh) at
! nnBfShp(nShell*(iaSh-1)+ibSh,iSym), a fastest), to the REC output F:
!   F(a,b) = F(a,b) + fK*K(a,b)                   (SymK = .false.)
!   F(a,b) = (F(a,b) + fK*K(a,b)) + fK*K(b,a)     (SymK = .true., in this order)
!   F (inout) REC; K (in) the blocked exchange (A1 per irrep); fK, SymK (in);
!   kOffSh(nShell,nSym), nnBfShp (in) the shell and shell-pair offsets (Fock_Build_LK)

  type(DSBA_Type), intent(inout) :: F
  type(DSBA_Type), intent(in) :: K
  real(kind=wp), intent(in) :: fK
  logical(kind=iwp), intent(in) :: SymK
  integer(kind=iwp), intent(in) :: kOffSh(:,:), nnBfShp(:,:)
  integer(kind=iwp) :: ia, iab, iag, iaSh, ib, ibg, ibSh, iOffA, iOffAB, iOffB, iSym, jab, jOffAB

  do iSym=1,nSym
    do iaSh=1,nShell
      iOffA = kOffSh(iaSh,iSym)
      do ibSh=1,nShell
        iOffAB = nnBfShp(nShell*(iaSh-1)+ibSh,iSym)
        jOffAB = nnBfShp(nShell*(ibSh-1)+iaSh,iSym)
        iOffB = kOffSh(ibSh,iSym)
        do ib=1,nBasSh(iSym,ibSh)
          do ia=1,nBasSh(iSym,iaSh)
            iab = nBasSh(iSym,iaSh)*(ib-1)+ia
            jab = nBasSh(iSym,ibSh)*(ia-1)+ib
            iag = iOffA+ia
            ibg = iOffB+ib
            if (SymK) then
              F%SB(iSym)%A2(iag,ibg) = F%SB(iSym)%A2(iag,ibg)+fK*K%SB(iSym)%A1(iOffAB+iab)+fK*K%SB(iSym)%A1(jOffAB+jab)
            else
              F%SB(iSym)%A2(iag,ibg) = F%SB(iSym)%A2(iag,ibg)+fK*K%SB(iSym)%A1(iOffAB+iab)
            end if
          end do
        end do
      end do
    end do
  end do

end subroutine LK_Fold_Sq

!***********************************************************************
subroutine XHdr_Fill(H,Kind,M,nX,jSym,JRED1,JRED2)
! The header of a vector cache of vector symmetry jSym (layout: module parameters XHdr_* and
! module Fock_Builder) for the writer; for XVec the batch structure (nVec, nVrs per reduced set) is
! filled in the loop over reduced sets.
!   H (out); Kind (in) XHdr_XVec or XHdr_AVec; M (in) the orbitals of the cache: XVec the factor
!   orbitals X%SB(iS)%A2(nBas,>=nX), AVec the active set A%SB(iS)%A2(>=nX,nBas); nX(8) (in) their
!   numbers; jSym, JRED1, JRED2 (in) (JRED1, JRED2 unused for AVec: pass 0)

  real(kind=wp), intent(out) :: H(:)
  integer(kind=iwp), intent(in) :: Kind, nX(8), jSym, JRED1, JRED2
  type(DSBA_Type), intent(in) :: M
  integer(kind=iwp) :: iS

  H(:) = Zero
  H(XHdr_iVer) = real(XHdr_Ver,kind=wp)
  H(XHdr_iKind) = real(Kind,kind=wp)
  H(XHdr_iSym) = real(nSym,kind=wp)
  H(XHdr_iBas:XHdr_iBas+nSym-1) = real(nBas(1:nSym),kind=wp)
  H(XHdr_iCho) = real(NumCho(jSym),kind=wp)
  H(XHdr_iOrb:XHdr_iOrb+nSym-1) = real(nX(1:nSym),kind=wp)
  do iS=1,nSym
    if (Kind == XHdr_XVec) then
      call XHdr_FP(M%SB(iS)%A2(:,1:nX(iS)),.false.,H(XHdr_iSum+iS-1),H(XHdr_iSq+iS-1),H(XHdr_iWgt+iS-1))
    else
      call XHdr_FP(M%SB(iS)%A2(1:nX(iS),:),.true.,H(XHdr_iSum+iS-1),H(XHdr_iSq+iS-1),H(XHdr_iWgt+iS-1))
    end if
  end do
  H(XHdr_iNoted) = Zero ! recompute not noted yet
  H(XHdr_iRed1) = real(JRED1,kind=wp)
  H(XHdr_iRed2) = real(JRED2,kind=wp)

end subroutine XHdr_Fill

!***********************************************************************
subroutine XHdr_FP(B,Trans,FSum,FSq,FWgt)
! The fingerprint of one irrep block of orbitals: the sum, the sum of squares and the sum weighted
! by the position, w(k,b) = (1+mod(31*k+17*b,97))/97 (k the orbital, b the basis function). The
! weighted sum sees what the other two do not: a permutation of orbitals, sign changes.
!   B (in) the block, B(b,k) (Trans = .false.) or B(k,b) (Trans = .true.); FSum, FSq, FWgt (out)

  real(kind=wp), intent(in) :: B(:,:)
  logical(kind=iwp), intent(in) :: Trans
  real(kind=wp), intent(out) :: FSum, FSq, FWgt
  integer(kind=iwp) :: i, j, k, l
  real(kind=wp) :: v

  FSum = Zero
  FSq = Zero
  FWgt = Zero
  do j=1,size(B,2,kind=iwp)
    do i=1,size(B,1,kind=iwp)
      if (Trans) then
        k = i
        l = j
      else
        k = j
        l = i
      end if
      v = B(i,j)
      FSum = FSum+v
      FSq = FSq+v**2
      FWgt = FWgt+v*real(1+mod(31*k+17*l,97),kind=wp)
    end do
  end do
  FWgt = FWgt/97.0_wp

end subroutine XHdr_FP

!***********************************************************************
function XHdr_Check(H,Kind,M,nX,jSym,JRED1,JRED2)
! .true. if the cache header H (written earlier by a writer) is valid for this call: same
! version, kind, nSym, nBas, NumCho(jSym), nX and fingerprint of the orbitals (relative XHdr_Tol).
! A header of another version (also version 1) or of kind 0 (writer did not finish) is invalid,
! i.e. the vectors are recomputed.
!   H (in); Kind, M, nX, jSym, JRED1, JRED2 (in) as for XHdr_Fill

  logical(kind=iwp) :: XHdr_Check
  real(kind=wp), intent(in) :: H(:)
  integer(kind=iwp), intent(in) :: Kind, nX(8), jSym, JRED1, JRED2
  type(DSBA_Type), intent(in) :: M
  integer(kind=iwp) :: i
  real(kind=wp) :: Ref(size(H))

  call XHdr_Fill(Ref,Kind,M,nX,jSym,JRED1,JRED2)
  XHdr_Check = .true.
  do i=1,XHdr_nChk
    ! (written as .not. <=: a NaN word makes the header invalid)
    if (.not. (abs(H(i)-Ref(i)) <= XHdr_Tol*max(One,abs(Ref(i))))) XHdr_Check = .false.
  end do

end function XHdr_Check

end module Fock_Build_LK_Mod
