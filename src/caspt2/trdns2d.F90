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
! 1994  PER-AAKE MALMQUIST                   *
! DEPARTMENT OF THEORETICAL CHEMISTRY        *
! UNIVERSITY OF LUND                         *
! SWEDEN                                     *
!--------------------------------------------*

subroutine TRDNS2D(IVEC,JVEC,DPT2,NDPT2,SCAL)
! Add to the diagonal blocks of transition density matrix,
!    DPT2(p,q) = Add <IVEC| E(p,q) |JVEC>,
! i.e. inactive/inactive, active/active, and virt/virt
! submatrices.IVEC, JVEC stands for the 1st-order perturbed
! CASPT2 wave functions in vectors nr IVEC, JVEC on LUSOLV.

#ifdef _MOLCAS_MPP_
use Para_Info, only: Is_Real_Par
#endif
use Case_Pairs, only: Cpl_K_Run
use EQSOLV, only: iCaseH1, iCaseH2, iDBMat, IVECC, LLIST, NLIST
use fake_GA, only: GA_Arrays
use caspt2_global, only: do_grad, imag_shift, LISTS, LUSBT, sigma_p_epsilon
use caspt2_module, only: nASup, nInDep, nISh, nISup, nOrb, nSym
use SC_NEVPT2, only: SC_NEVPT2_Amplitude, SC_NEVPT2_NINDEP, SC_Prop
use Schur_Solver, only: DirectH_Chunks, DirectH_Grad, Schur_H_Chunk, Schur_H_Get, Schur_H_Get_Begin, Schur_H_Get_Free, &
                        Schur_H_nBatch
use Symmetry_Info, only: Mul
use BLAS_wrappers, only: dgemm_
use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Zero, One, Two
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: IVEC, JVEC, NDPT2
real(kind=wp), intent(inout) :: DPT2(NDPT2)
real(kind=wp), intent(in) :: SCAL
integer(kind=iwp) :: ICASE, ISYM, jD, lg_v1, lg_v2, NAS, NIN, NIS, nVec
logical(kind=iwp) :: HChunks
real(kind=wp), allocatable :: BD(:), ID(:)

if (SC_Prop) then
  !! Ensure that the original NASUP is not used
  if (sigma_p_epsilon /= Zero) then
    call warningMessage(2,'sigma regularization cannot be used for SC-NEVPT2 properties.')
    call quit_onUserError()
  end if
  ! SC-NEVPT2 does not use linearly-dependence basis, so replace NINDEP with NASUP
  call SC_NEVPT2_NINDEP(1)
end if

! Case H in chunks (direct case H of a single-state gradient, Schur_Solver): case H is formed again batch by batch, and its
! contributions are added after the loop (TRDNS2D_H)
HChunks = DirectH_Chunks .and. DirectH_Grad

! Inact/Inact and Virt/Virt blocks:
do ICASE=1,13
  if (HChunks .and. (ICASE >= iCaseH1)) cycle
  !if ((icase /= 12) .and. (icase /= 13)) cycle ! H
  do ISYM=1,NSYM
    NIN = NINDEP(ISYM,ICASE)
    if (NIN == 0) cycle
    NIS = NISUP(ISYM,ICASE)
    NVEC = NIN*NIS
    if (NVEC == 0) cycle
    !! lg_V1: T+lambda
    !! lg_V2: T
    !! IVEC = iVecX
    !! JVEC = iVecR
    call RHS_ALLO(NIN,NIS,lg_V1)
    call RHS_READ_SR(lg_V1,ICASE,ISYM,IVEC)
    !! lg_V1 is IVECW if SC-NEVPT2
    if (SC_prop) call SC_NEVPT2_Amplitude(NIN,NIS,iCase,iSym,lg_V1)
    if ((IVEC == JVEC) .and. (.not. SC_prop)) then
      lg_V2 = lg_V1
    else
      call RHS_ALLO(NIN,NIS,lg_V2)
      call RHS_READ_SR(lg_V2,ICASE,ISYM,JVEC)
      if (SC_prop) then
        if (do_grad) then
          !! lg_V2 = IVECW
          call SC_NEVPT2_Amplitude(NIN,NIS,iCase,iSym,lg_V2)
        else
          call RHS_SCAL(NIN,NIS,lg_V2,Zero)
          call RHS_STRANS(NIN,NIS,+One,lg_V1,lg_V2,ICASE,ISYM)
        end if
      else
        if (do_grad) then
          call RHS_SCAL(NIN,NIS,lg_V1,SCAL)
          if (sigma_p_epsilon /= Zero) then
            !! derivative of the numerator
            !! multiply the lambda part (lg_V2) only
            nAS = nASUP(iSym,iCase)
            call mma_allocate(BD,nAS,Label='BD')
            call mma_allocate(ID,nIS,Label='ID')
            jD = iDBMat(iSym,iCase)
            call dDaFile(LUSBT,2,BD,nAS,jD)
            call dDaFile(LUSBT,2,ID,nIS,jD)
            call CASPT2_ResD(3,nIN,nIS,lg_V2,lg_V1,BD,ID)
            call mma_deallocate(BD)
            call mma_deallocate(ID)
          end if
          call RHS_DAXPY(NIN,NIS,One,lg_V2,lg_V1)
          call RHS_READ_SR(lg_V2,ICASE,ISYM,IVEC)
        end if
      end if
    end if

#   ifdef _MOLCAS_MPP_
    if (Is_Real_Par()) then
      call DIADNS_MPP(ISYM,ICASE,lg_V1,lg_V2,DPT2,NDPT2,LISTS,size(LISTS,kind=iwp))
    else
#   endif
      call DIADNS(ISYM,ICASE,NIN,NIS,GA_Arrays(lg_V1)%A,GA_Arrays(lg_V2)%A,GA_Arrays(lg_V1)%A,GA_Arrays(lg_V2)%A,DPT2,nDPT2, &
                  LISTS,size(LISTS,kind=iwp))
#   ifdef _MOLCAS_MPP_
    end if
#   endif
    if (do_grad .and. ((.not. SC_prop) .and. ((imag_shift /= Zero) .or. (sigma_p_epsilon /= Zero)))) then
      !! for sigma-p CASPT2, derivative of the denominator
      nAS = nASUP(iSym,iCase)
      call mma_allocate(BD,nAS,Label='BD')
      call mma_allocate(ID,nIS,Label='ID')
      jD = iDBMat(iSym,iCase)
      call dDaFile(LUSBT,2,BD,nAS,jD)
      call dDaFile(LUSBT,2,ID,nIS,jD)

      call RHS_READ_SR(lg_V1,ICASE,ISYM,IVEC)
      call RHS_READ_SR(lg_V2,ICASE,ISYM,JVEC)
      call CASPT2_ResD(2,nIN,nIS,lg_V1,lg_V2,BD,ID)

      DPT2(:) = -DPT2(:)
#     ifdef _MOLCAS_MPP_
      if (Is_Real_Par()) then
        call DIADNS_MPP(ISYM,ICASE,lg_V1,lg_V2,DPT2,NDPT2,LISTS,size(LISTS,kind=iwp))
      else
#     endif
        call DIADNS(ISYM,ICASE,NIN,NIS,GA_Arrays(lg_V1)%A,GA_Arrays(lg_V2)%A,GA_Arrays(lg_V1)%A,GA_Arrays(lg_V2)%A,DPT2,nDPT2, &
                    LISTS,size(LISTS,kind=iwp))
#     ifdef _MOLCAS_MPP_
      end if
#     endif
      DPT2(:) = -DPT2(:)
      call mma_deallocate(BD)
      call mma_deallocate(ID)
    end if

    call RHS_FREE(lg_V1)
    if ((IVEC /= JVEC) .or. SC_prop) call RHS_FREE(lg_V2)
  end do
end do
if (HChunks) call TRDNS2D_H()
#ifdef _MOLCAS_MPP_
if (Is_Real_Par()) call GADGOP(DPT2,NDPT2,'+')
#endif

if (SC_Prop) call SC_NEVPT2_NINDEP(2)

contains

subroutine TRDNS2D_H()
  ! The case-H (12,13) contributions of TRDNS2D for a single-state gradient with case H in chunks (serial; IVEC = iVecX,
  ! the amplitudes T, JVEC = iVecR, lambda). Case H is formed again batch by batch (Schur_H_Get: x_H and lambda_H), and
  ! V1, V2 are formed from them with the operations of the loop above: form 1, V1 = SCAL T + lambda (lambda first
  ! multiplied for the numerator derivative of sigma-p), V2 = T; form 2 (imaginary shift, sigma-p), V1 = T, V2 = lambda
  ! by the denominator derivative, subtracted. The virtual part of DIADNS is local to the columns of a chunk (Form_V,
  ! DIADNS per batch). The inactive part, D(I,J) -= sum_K V2(:,KI).V1(:,KJ), couples the columns (K,I) and (K,J), which
  ! may be in different batches: it runs over the pairs of batches p <= q, holding T and lambda of p while every q >= p
  ! is formed again, with V1 and V2 of both forms formed column by column from them (Inact_Pair). Batch q is formed
  ! n(n+1)/2 times in all for n batches, i.e. (n+1)/2 times the work of forming case H once (Schur_H_Get). Order of the
  ! sums: batches p ascending, then q ascending, the terms (p,q) before (q,p), form 1 before form 2; in each pair symmetry
  ! K, then inactive index K ascending. The sums are those of whole blocks in another order.

  integer(kind=iwp) :: iB, iC, iForm, iQ, iS, jHi, jLo, jP(2,8,iCaseH1:iCaseH2), lgL, lgP(2,8,iCaseH1:iCaseH2), lgV1, lgV2, lgX, &
                       nB, NCol, nForm, NX, NXR
  real(kind=wp) :: Dum(1)
  real(kind=wp), allocatable :: W1(:), W2(:), X1(:), X2(:), XT(:)

  if ((.not. do_grad) .or. (IVEC == JVEC) .or. SC_prop) call SysAbendMsg('TRDNS2D_H','case H in chunks','gradient (T, lambda) only')
  NXR = 0
  do iS=1,NSYM
    do iC=iCaseH1,iCaseH2
      NXR = max(NXR,NINDEP(iS,iC))
    end do
  end do
  NX = max(1,NXR*maxval(NISH(1:NSYM)))
  call mma_allocate(X1,NX,Label='X1')
  call mma_allocate(X2,NX,Label='X2')
  call mma_allocate(XT,max(1,maxval(NISH(1:NSYM))**2),Label='XT')
  call mma_allocate(W1,max(1,NXR),Label='W1')
  call mma_allocate(W2,max(1,NXR),Label='W2')
  nForm = 1
  if ((imag_shift /= Zero) .or. (sigma_p_epsilon /= Zero)) nForm = 2

  nB = Schur_H_nBatch()
  call Schur_H_Get_Begin(JVEC)
  do iB=1,nB
    call Schur_H_Get(iB,IVECC)
    lgP(:,:,:) = 0
    do iC=iCaseH1,iCaseH2
      do iS=1,NSYM
        call Schur_H_Chunk(iS,iC,lgX,lgL,jLo,jHi)
        if (lgX == 0) cycle
        NCol = jHi-jLo+1
        jP(:,iS,iC) = [jLo,jHi]
        ! Hold T and lambda of batch p
        call Copy_Raw(NINDEP(iS,iC),NCol,lgX,lgP(1,iS,iC))
        call Copy_Raw(NINDEP(iS,iC),NCol,lgL,lgP(2,iS,iC))
        do iForm=1,nForm
          ! (Form_V changes the arrays of Schur_H_Get: start the second form again from T and lambda)
          if (iForm == 2) then
            call RHS_SCAL(NINDEP(iS,iC),NCol,lgX,Zero)
            call RHS_DAXPY(NINDEP(iS,iC),NCol,One,lgP(1,iS,iC),lgX)
            call RHS_SCAL(NINDEP(iS,iC),NCol,lgL,Zero)
            call RHS_DAXPY(NINDEP(iS,iC),NCol,One,lgP(2,iS,iC),lgL)
          end if
          call Form_V(iForm,iS,iC,jLo,jHi,lgX,lgL,lgV1,lgV2)
          ! Virtual part (the columns of the chunk); the second form is subtracted, as in the loop above
          if (iForm == 2) DPT2(:) = -DPT2(:)
          call DIADNS(iS,iC,0,NCol,Dum,Dum,GA_Arrays(lgV1)%A,GA_Arrays(lgV2)%A,DPT2,nDPT2,LISTS,size(LISTS,kind=iwp))
          if (iForm == 2) DPT2(:) = -DPT2(:)
        end do
        ! Inactive part within batch p
        call Inact_Pair(nForm,iS,iC,lgP(:,iS,iC),jLo,jHi,lgP(:,iS,iC),jLo,jHi,X1,X2,XT,W1,W2)
      end do
    end do
    ! The inactive part between batch p and the batches q > p
    do iQ=iB+1,nB
      call Schur_H_Get(iQ,IVECC)
      do iC=iCaseH1,iCaseH2
        do iS=1,NSYM
          if (lgP(1,iS,iC) == 0) cycle
          call Schur_H_Chunk(iS,iC,lgX,lgL,jLo,jHi)
          if (lgX == 0) cycle
          call Inact_Pair(nForm,iS,iC,lgP(:,iS,iC),jP(1,iS,iC),jP(2,iS,iC),[lgX,lgL],jLo,jHi,X1,X2,XT,W1,W2)
          call Inact_Pair(nForm,iS,iC,[lgX,lgL],jLo,jHi,lgP(:,iS,iC),jP(1,iS,iC),jP(2,iS,iC),X1,X2,XT,W1,W2)
        end do
      end do
    end do
    do iC=iCaseH1,iCaseH2
      do iS=1,NSYM
        if (lgP(1,iS,iC) /= 0) call RHS_FREE(lgP(1,iS,iC))
        if (lgP(2,iS,iC) /= 0) call RHS_FREE(lgP(2,iS,iC))
      end do
    end do
  end do
  call Schur_H_Get_Free()
  call mma_deallocate(X1)
  call mma_deallocate(X2)
  call mma_deallocate(XT)
  call mma_deallocate(W1)
  call mma_deallocate(W2)

end subroutine TRDNS2D_H

subroutine Copy_Raw(NR,NC,lgS,lgT)
  ! lgT := a new array with a copy of lgS (NR x NC).

  integer(kind=iwp), intent(in) :: NR, NC, lgS
  integer(kind=iwp), intent(out) :: lgT

  call RHS_ALLO(NR,NC,lgT)
  call RHS_SCAL(NR,NC,lgT,Zero)
  call RHS_DAXPY(NR,NC,One,lgS,lgT)

end subroutine Copy_Raw

subroutine Form_V(iForm,iS,iC,jLo,jHi,lgA,lgB,lgV1,lgV2)
  ! V1, V2 of the loop above for columns jLo..jHi of block (iS,iC), in place, from T in lgA and lambda in lgB.
  ! iForm       in  1 or 2, see TRDNS2D_H
  ! iS, iC      in  block
  ! jLo, jHi    in  columns
  ! lgA, lgB    in  arrays with T and lambda; changed
  ! lgV1, lgV2  out the arrays that hold V1 and V2 (lgA or lgB)

  integer(kind=iwp), intent(in) :: iForm, iS, iC, jLo, jHi, lgA, lgB
  integer(kind=iwp), intent(out) :: lgV1, lgV2
  integer(kind=iwp) :: NC
  real(kind=wp), allocatable :: BDB(:), IDB(:)

  NC = jHi-jLo+1
  call Get_D(iS,iC,BDB,IDB)
  if (iForm == 1) then
    ! V1 = SCAL T + lambda (lambda first multiplied for the numerator derivative of sigma-p), V2 = T
    if (sigma_p_epsilon /= Zero) call CASPT2_ResD(3,NINDEP(iS,iC),NC,lgB,lgA,BDB,IDB(jLo:jHi))
    call RHS_DAXPY(NINDEP(iS,iC),NC,SCAL,lgA,lgB)
    lgV1 = lgB
    lgV2 = lgA
  else
    call CASPT2_ResD(2,NINDEP(iS,iC),NC,lgA,lgB,BDB,IDB(jLo:jHi))
    lgV1 = lgA
    lgV2 = lgB
  end if
  call mma_deallocate(BDB)
  call mma_deallocate(IDB)

end subroutine Form_V

subroutine Get_D(iS,iC,BDB,IDB)
  ! The diagonal of H0 of block (iS,iC): BDB (active superindex) and IDB (inactive superindex), from LUSBT.

  integer(kind=iwp), intent(in) :: iS, iC
  real(kind=wp), allocatable, intent(out) :: BDB(:), IDB(:)
  integer(kind=iwp) :: JDB

  call mma_allocate(BDB,nASUP(iS,iC),Label='BD')
  call mma_allocate(IDB,NISUP(iS,iC),Label='ID')
  JDB = iDBMat(iS,iC)
  call dDaFile(LUSBT,2,BDB,nASUP(iS,iC),JDB)
  call dDaFile(LUSBT,2,IDB,NISUP(iS,iC),JDB)

end subroutine Get_D

subroutine Inact_Pair(nForm,iS,iC,lgA,jLoA,jHiA,lgB,jLoB,jHiB,XA,XB,XT,W1,W2)
  ! The inactive part of DIADNS for case H between two column ranges of block (iS,iC), for the forms 1..nForm (see
  ! TRDNS2D_H): D(I,J) -= sum_K sum_MU V2(MU,KI) V1(MU,KJ) (form 2: +=), with V2 from T and lambda of the columns
  ! jLoA..jHiA (lgA(1), lgA(2)) and V1 from those of jLoB..jHiB (lgB). Per inactive index K, the columns (K,I) in the
  ! ranges are unfolded into XA(MU,m), XB(MU,m) (list 14 for HP, 15 for HM, as DIADNS) with V1, V2 formed column by
  ! column (Unfold), multiplied (one DGEMM over the unfolded columns), and added to D at (I,J).
  ! nForm               in  number of forms
  ! iS, iC              in  block
  ! lgA, jLoA, jHiA     in  T and lambda of the columns of V2
  ! lgB, jLoB, jHiB     in  T and lambda of the columns of V1
  ! XA, XB, XT, W1, W2  -   work (NROW x max NISH each, max NISH**2, NROW each)

  integer(kind=iwp), intent(in) :: nForm, iS, iC, lgA(2), jLoA, jHiA, lgB(2), jLoB, jHiB
  real(kind=wp), intent(inout) :: XA(:), XB(:), XT(:), W1(:), W2(:)
  integer(kind=iwp) :: IA, IB, IDIJ, IdxA(maxval(NISH(1:NSYM))), IdxB(maxval(NISH(1:NSYM))), iForm, ILST, ISYMI, ISYMK, ISYS, &
                       KLST, LLST, mA, mB, NI, NK, NLST, NLSTK, NO, NROW
  real(kind=wp) :: Alpha, VALS(2)
  real(kind=wp), allocatable :: BDB(:), IDB(:)
  real(kind=wp), parameter :: SQR2 = sqrt(Two)

  NROW = NINDEP(iS,iC)
  if (iC == iCaseH1) then
    VALS(:) = [One,SQR2]
  else
    VALS(:) = [One,-One]
  end if
  call Get_D(iS,iC,BDB,IDB)
  do iForm=1,nForm
    Alpha = -One
    if (iForm == 2) Alpha = One
    do ISYMK=1,NSYM
      ISYMI = Mul(ISYMK,iS)
      NK = NISH(ISYMK)
      NI = NISH(ISYMI)
      if (NK*NI == 0) cycle
      LLST = LLIST(ISYMK,iS,14+iC-iCaseH1)
      NLST = NLIST(ISYMK,iS,14+iC-iCaseH1)
      if (NLST == 0) cycle
      IDIJ = 1
      do ISYS=1,ISYMI-1
        IDIJ = IDIJ+NORB(ISYS)**2
      end do
      NO = NORB(ISYMI)
      ! The list entries (K,I,KI) come ordered by K: those of one K at a time (as DIADNS)
      ILST = 1
      do while (ILST <= NLST)
        NLSTK = Cpl_K_Run(LISTS,LLST,NLST,ILST)
        KLST = LLST+4*(ILST-1)
        call Unfold(iForm,2,KLST,NLSTK,lgA,jLoA,jHiA,NROW,VALS,BDB,IDB,XA,IdxA,mA,W1,W2)
        call Unfold(iForm,1,KLST,NLSTK,lgB,jLoB,jHiB,NROW,VALS,BDB,IDB,XB,IdxB,mB,W1,W2)
        if (mA*mB > 0) then
          call DGEMM_('T','N',mA,mB,NROW,Alpha,XA,NROW,XB,NROW,Zero,XT,mA)
          do IB=1,mB
            do IA=1,mA
              DPT2(IDIJ+IdxA(IA)-1+NO*(IdxB(IB)-1)) = DPT2(IDIJ+IdxA(IA)-1+NO*(IdxB(IB)-1))+XT(IA+mA*(IB-1))
            end do
          end do
        end if
        ILST = ILST+NLSTK
      end do
    end do
  end do
  call mma_deallocate(BDB)
  call mma_deallocate(IDB)

end subroutine Inact_Pair

subroutine Unfold(iForm,iV,KLST,NL,lg,jLo,jHi,NROW,VALS,BDB,IDB,X,Idx,m,W1,W2)
  ! X(:,m) := V Vi(:,KI) for the NL list entries (K,I,KI,iV) from LISTS(KLST) with KI in jLo..jHi, Idx(m) := I (as
  ! MLTUNF does for the whole block), for Inact_Pair, with Vi (V1 or V2 of form iForm, see TRDNS2D_H) formed for the
  ! column from T (lg(1)) and lambda (lg(2)) with the operations of Form_V (CASPT2_ResD2 for one column).
  ! iForm, iV   in   form, and 1 for V1 or 2 for V2
  ! NROW, VALS  in   rows of the block, the factors of the list
  ! BDB, IDB    in   the diagonal of H0 of the block
  ! W1, W2      -    work (NROW each)

  integer(kind=iwp), intent(in) :: iForm, iV, KLST, NL, lg(2), jLo, jHi, NROW
  real(kind=wp), intent(in) :: VALS(2), BDB(:), IDB(:)
  real(kind=wp), intent(inout) :: X(:), W1(:), W2(:)
  integer(kind=iwp), intent(out) :: Idx(:), m
  integer(kind=iwp) :: IE, IT, KI, L

  m = 0
  do IE=1,NL
    L = KLST+4*(IE-1)
    KI = LISTS(L+2)
    if ((KI < jLo) .or. (KI > jHi)) cycle
    m = m+1
    Idx(m) = LISTS(L+1)
    IT = NROW*(KI-jLo)
    W1(1:NROW) = GA_Arrays(lg(1))%A(IT+1:IT+NROW)
    W2(1:NROW) = GA_Arrays(lg(2))%A(IT+1:IT+NROW)
    if (iForm == 1) then
      if (iV == 1) then
        ! V1 = SCAL T + lambda
        if (sigma_p_epsilon /= Zero) call CASPT2_ResD2(3,NROW,1,W2,W1,NROW,BDB,IDB(KI:KI))
        W2(1:NROW) = W2(1:NROW)+SCAL*W1(1:NROW)
        W1(1:NROW) = W2(1:NROW)
      end if
      ! (V2 = T is in W1)
    else
      call CASPT2_ResD2(2,NROW,1,W1,W2,NROW,BDB,IDB(KI:KI))
      if (iV == 2) W1(1:NROW) = W2(1:NROW)
    end if
    X(1+NROW*(m-1):NROW*m) = VALS(LISTS(L+3))*W1(1:NROW)
  end do

end subroutine Unfold

end subroutine TRDNS2D
