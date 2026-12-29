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

!> SGUGA: H|Psi> of a split graph on the GPU, the algorithm of sg_h_psi (CAS;
!> sg_h_psi_ras for RAS: SG_GPU_H_Psi_RAS) with the vectors on the device: per symmetry block of orbital pairs
!> D(:,p) = S_p|Psi>, W = D G, H|Psi> += S_q W(:,q), with the block operations
!> of S_p recorded once from SG_Epq_Psi (a plan, see SGUGA_GPU_Rec) and executed
!> by sguga_cuda.cu. Only in builds with CUDA (CUBLAS); SG_GPU_H_Psi returns
!> Done = .false. (and Sigma unchanged) whenever the CPU has to do the work:
!> the GPU not allowed (SG_GPU_Config, from the CI library: RASSCF with one
!> process and no NOGPu keyword), no GPU, a small CI space, not enough device
!> memory.
module SGUGA_Sigma_GPU

#ifdef _CUDA_BLAS_
use, intrinsic :: iso_c_binding, only: c_int64_t
use SGUGA_CUDA_Interface, only: sguga_cuda_gram, sguga_cuda_hpsi_begin, sguga_cuda_hpsi_block, sguga_cuda_hpsi_end, &
                                sguga_cuda_plan_find, sguga_cuda_plan_store, sguga_cuda_trans_begin, sguga_cuda_trans_block, &
                                sguga_cuda_work_begin, sguga_cuda_work_dmul, sguga_cuda_work_dot, sguga_cuda_work_end, &
                                sguga_cuda_work_epq, sguga_cuda_work_epq_acc, sguga_cuda_work_gemm, sguga_cuda_work_get, &
                                sguga_cuda_work_put
use SGUGA_GPU_Rec, only: SG_Rec_F, SG_Rec_I, SG_Rec_n, SG_Rec_nF, SG_Rec_nI, SG_Rec_R
#endif
use SGUGA_GPU_Rec, only: SG_Rec_Begin, SG_Rec_End, SG_Rec_Item, SG_Rec_Replay
use SGUGA_Epq, only: SG_Epq_Psi
#ifdef _CUDA_BLAS_
use SGUGA_Core, only: CIStruct, EXStruct, SG_Level_Map, SG_No_Reuse, SGStruct
#else
use SGUGA_Core, only: CIStruct, EXStruct, SG_No_Reuse, SGStruct
#endif
#ifdef _CUDA_BLAS_
use Index_functions, only: iTri, nTri_Elem
#else
use Index_functions, only: nTri_Elem
#endif
use Symmetry_Info, only: Mul
use stdalloc, only: mma_allocate, mma_deallocate
#ifdef _CUDA_BLAS_
use Constants, only: Zero, One, Half
use Definitions, only: wp, iwp, u6
#else
use Constants, only: Zero, One
use Definitions, only: wp, iwp
#endif

implicit none
private

public :: SG_Check_Rec_Replay, SG_GPU_Config, SG_GPU_Dens_Begin, SG_GPU_Dens_End, SG_GPU_Gram, SG_GPU_H_Op, SG_GPU_H_Psi, &
          SG_GPU_H_Psi_RAS, SG_GPU_Trans_Two_PDM, SG_GPU_Work_Begin, SG_GPU_Work_DMul, SG_GPU_Work_Dot, SG_GPU_Work_End, &
          SG_GPU_Work_Epq, SG_GPU_Work_Epq_Acc, SG_GPU_Work_Gemm, SG_GPU_Work_Get, SG_GPU_Work_Put

#ifdef _CUDA_BLAS_
! the GPU may be used, for CI spaces of at least Min_CSF CSFs (SG_GPU_Config)
integer(kind=iwp) :: Min_CSF = 20000
logical(kind=iwp) :: GPU_On = .false.
! the last graph label given out (EXS%GPU_Id)
integer(kind=iwp) :: Last_Id = 0
! the use of the GPU was reported
logical(kind=iwp) :: Told = .false., Told_D = .false., Told_Op = .false., Told_T = .false., Told_W = .false.
! a fallback to the CPU (the GPU was chosen, but could not do the work) was reported
logical(kind=iwp) :: Told_F = .false.
! the length of the columns of the work matrix (SG_GPU_Work_Begin; 0: none)
integer(kind=iwp) :: Work_nRow = 0
#endif

contains

!> H|Psi> on the GPU (see the module); the arguments are those of sg_h_psi.
subroutine SG_GPU_H_Psi(SGS,CIS,EXS,Psi,nCSFs,PsiSym,Sigma,TUVX_Tri,nTUVX_Tri,TU_Tri,nTU_Tri,Done)

  type(SGStruct), intent(in) :: SGS
  type(CIStruct), intent(in) :: CIS
  type(EXStruct), intent(inout) :: EXS
  integer(kind=iwp), intent(in) :: nCSFs, PsiSym, nTUVX_Tri, nTU_Tri
  real(kind=wp), intent(in) :: Psi(nCSFs), TUVX_Tri(nTUVX_Tri), TU_Tri(nTU_Tri)
  real(kind=wp), intent(inout) :: Sigma(nCSFs)
  logical(kind=iwp), intent(out) :: Done
# ifdef _CUDA_BLAS_
  integer(kind=iwp) :: ijSym, iOrb, jOrb, kOrb, mCSFs, nOrb, nP, p, q, SigmaSym
  integer(kind=c_int64_t) :: iOK
  real(kind=wp) :: TwoInt
  integer(kind=iwp), allocatable :: PI(:), PJ(:)
  real(kind=wp), allocatable :: G(:,:), H1(:)
# endif

  Done = .false.
# ifdef _CUDA_BLAS_
  if ((.not. GPU_On) .or. (nCSFs < Min_CSF)) return
  if (EXS%GPU_Id == 0) then
    Last_Id = Last_Id+1
    EXS%GPU_Id = Last_Id
  end if

  nOrb = SGS%nLev
  call mma_allocate(PI,max(1,nTri_Elem(nOrb)),Label='PI_GPU')
  call mma_allocate(PJ,max(1,nTri_Elem(nOrb)),Label='PJ_GPU')

  iOK = sguga_cuda_hpsi_begin(Psi,int(nCSFs,kind=c_int64_t),int(nCSFs,kind=c_int64_t))
  do ijSym=1,SGS%nSym
    if (iOK /= 1) exit
    ! the orbital pairs i >= j of symmetry ijSym, in the order of sg_h_psi
    nP = 0
    do iOrb=1,nOrb
      do jOrb=1,iOrb
        if (MUL(SGS%ISM(iOrb),SGS%ISM(jOrb)) /= ijSym) cycle
        nP = nP+1
        PI(nP) = iOrb
        PJ(nP) = jOrb
      end do
    end do
    SigmaSym = MUL(PsiSym,ijSym)
    mCSFs = CIS%nCSF(SigmaSym)
    if ((nP == 0) .or. (mCSFs == 0)) cycle
    ! the plans of S_p on vectors of symmetry PsiSym (D) and SigmaSym (scatter)
    call Get_Plan(SGS,CIS,EXS,PsiSym,ijSym,nP,PI,PJ,.false.,iOK)
    if ((iOK == 1) .and. (SigmaSym /= PsiSym)) call Get_Plan(SGS,CIS,EXS,SigmaSym,ijSym,nP,PI,PJ,.false.,iOK)
    if (iOK /= 1) exit
    ! G(q,p) = 1/2 (q|p) and h'_p = h_p - 1/2 sum_k (pk|kp) (totally symmetric pairs)
    call mma_allocate(G,nP,nP,Label='G_GPU')
    call mma_allocate(H1,nP,Label='H1_GPU')
    do p=1,nP
      do q=1,nP
        G(q,p) = Half*TUVX_Tri(iTri(iTri(PI(q),PJ(q)),iTri(PI(p),PJ(p))))
      end do
      H1(p) = Zero
      if (ijSym == 1) then
        TwoInt = Zero
        do kOrb=1,nOrb
          TwoInt = TwoInt+TUVX_Tri(iTri(iTri(PI(p),kOrb),iTri(kOrb,PJ(p))))
        end do
        H1(p) = TU_Tri(iTri(PI(p),PJ(p)))-Half*TwoInt
      end if
    end do
    iOK = sguga_cuda_hpsi_block(int(EXS%GPU_Id,kind=c_int64_t),Plan_Sym(PsiSym,ijSym),Plan_Sym(SigmaSym,ijSym), &
                                1_c_int64_t,int(mCSFs,kind=c_int64_t),int(nP,kind=c_int64_t),int(nP,kind=c_int64_t),G,H1, &
                                merge(1_c_int64_t,0_c_int64_t,ijSym == 1))
    call mma_deallocate(G)
    call mma_deallocate(H1)
  end do
  iOK = sguga_cuda_hpsi_end(Sigma,iOK)
  Done = iOK == 1
  if (.not. Done) call Fallback('sigma')
  if (Done .and. (.not. Told)) then
    write(u6,'(1X,A)') 'SGUGA: the sigma vectors are computed on the GPU'
    Told = .true.
  end if

  call mma_deallocate(PJ)
  call mma_deallocate(PI)
# else
# include "macros.fh"
  unused_var(SGS)
  unused_var(CIS)
  unused_var(EXS)
  unused_var(Psi)
  unused_var(PsiSym)
  unused_var(Sigma)
  unused_var(TUVX_Tri)
  unused_var(TU_Tri)
# endif

end subroutine SG_GPU_H_Psi

!> H|Psi> of a RAS space on the GPU, the algorithm of sg_h_psi_ras (operator
!> order of Olsen et al., so that the intermediate states E_ij|Psi> need no
!> CSFs outside the space): per symmetry block of level pairs, D(:,p) =
!> E_ij|Psi> for the ordered pairs (the items of the split plans: E_ij for
!> i >= j, then E_ji, empty for i = j), W = D G^T with G(kl,ij) = f (kl|ij)
!> for kl >= ij (ij = (i-1) nLev+j) and k >= i (f = 1/2 for kl = ij), zero
!> otherwise, and H|Psi> += E_kl W(:,kl). The arguments are those of
!> sg_h_psi_ras; Done as in SG_GPU_H_Psi.
subroutine SG_GPU_H_Psi_RAS(SGS,CIS,EXS,Psi,nCSFs,PsiSym,Sigma,TUVX_Tri,nTUVX_Tri,TU_Tri,nTU_Tri,Done)

  type(SGStruct), intent(in) :: SGS
  type(CIStruct), intent(in) :: CIS
  type(EXStruct), intent(inout) :: EXS
  integer(kind=iwp), intent(in) :: nCSFs, PsiSym, nTUVX_Tri, nTU_Tri
  real(kind=wp), intent(in) :: Psi(nCSFs), TUVX_Tri(nTUVX_Tri), TU_Tri(nTU_Tri)
  real(kind=wp), intent(inout) :: Sigma(nCSFs)
  logical(kind=iwp), intent(out) :: Done
# ifdef _CUDA_BLAS_
  integer(kind=iwp) :: iA, ijSym, iLev, iOrb, jLev, jOrb, kLev, lLev, mCSFs, mLev, nI, nLev, nP, p, q, SigmaSym
  integer(kind=c_int64_t) :: iOK
  real(kind=wp) :: Fact
  integer(kind=iwp), allocatable :: IL(:), JL(:), L2Orb(:), PI(:), PJ(:)
  real(kind=wp), allocatable :: G(:,:), H1(:)
# endif

  Done = .false.
# ifdef _CUDA_BLAS_
  if ((.not. GPU_On) .or. (nCSFs < Min_CSF)) return
  if (EXS%GPU_Id == 0) then
    Last_Id = Last_Id+1
    EXS%GPU_Id = Last_Id
  end if

  nLev = SGS%nLev
  ! level -> active orbital (symmetry-blocked order of TU/TUVX)
  call mma_allocate(L2Orb,nLev,Label='L2Orb_GPU')
  call SG_Level_Map(SGS,L2Orb)
  call mma_allocate(PI,max(1,nTri_Elem(nLev)),Label='PI_GPU')
  call mma_allocate(PJ,max(1,nTri_Elem(nLev)),Label='PJ_GPU')
  call mma_allocate(IL,max(1,2*nTri_Elem(nLev)),Label='IL_GPU')
  call mma_allocate(JL,max(1,2*nTri_Elem(nLev)),Label='JL_GPU')

  iOK = sguga_cuda_hpsi_begin(Psi,int(nCSFs,kind=c_int64_t),int(nCSFs,kind=c_int64_t))
  do ijSym=1,SGS%nSym
    if (iOK /= 1) exit
    ! the level pairs i >= j of symmetry ijSym (those of the split plans)
    nP = 0
    do iLev=1,nLev
      do jLev=1,iLev
        if (MUL(SGS%ISM(iLev),SGS%ISM(jLev)) /= ijSym) cycle
        nP = nP+1
        PI(nP) = iLev
        PJ(nP) = jLev
      end do
    end do
    SigmaSym = MUL(PsiSym,ijSym)
    mCSFs = CIS%nCSF(SigmaSym)
    if ((nP == 0) .or. (mCSFs == 0)) cycle
    ! the plans of E_ij, E_ji on vectors of symmetry PsiSym (D) and SigmaSym (scatter)
    call Get_Plan(SGS,CIS,EXS,PsiSym,ijSym,nP,PI,PJ,.true.,iOK)
    if ((iOK == 1) .and. (SigmaSym /= PsiSym)) call Get_Plan(SGS,CIS,EXS,SigmaSym,ijSym,nP,PI,PJ,.true.,iOK)
    if (iOK /= 1) exit
    ! the ordered pair (IL,JL) of every item, IL = 0 for the empty items
    nI = 2*nP
    do p=1,nP
      IL(p) = PI(p)
      JL(p) = PJ(p)
      IL(nP+p) = PJ(p)
      JL(nP+p) = PI(p)
      if (PI(p) == PJ(p)) IL(nP+p) = 0
    end do
    call mma_allocate(G,nI,nI,Label='G_GPU')
    call mma_allocate(H1,nI,Label='H1_GPU')
    G(:,:) = Zero
    H1(:) = Zero
    do p=1,nI
      iLev = IL(p)
      if (iLev == 0) cycle
      jLev = JL(p)
      iOrb = L2Orb(iLev)
      jOrb = L2Orb(jLev)
      do q=1,nI
        kLev = IL(q)
        if (kLev == 0) cycle
        lLev = JL(q)
        if ((kLev-1)*nLev+lLev < (iLev-1)*nLev+jLev) cycle
        if (kLev < iLev) cycle
        Fact = One
        if (q == p) Fact = Half
        G(q,p) = Fact*TUVX_Tri(iTri(iTri(L2Orb(kLev),L2Orb(lLev)),iTri(iOrb,jOrb)))
      end do
      ! the one-electron part h'_ij E_ij of sg_h_psi_ras
      if (ijSym == 1) then
        H1(p) = TU_Tri(iTri(iOrb,jOrb))
        do mLev=1,iLev-1
          iA = L2Orb(mLev)
          H1(p) = H1(p)-TUVX_Tri(iTri(iTri(iOrb,iA),iTri(iA,jOrb)))
        end do
        if (iLev > jLev) then
          H1(p) = H1(p)-TUVX_Tri(iTri(iTri(iOrb,iOrb),iTri(iOrb,jOrb)))
        else if (iLev == jLev) then
          H1(p) = H1(p)-Half*TUVX_Tri(iTri(iTri(iOrb,iOrb),iTri(iOrb,iOrb)))
        end if
      end if
    end do
    iOK = sguga_cuda_hpsi_block(int(EXS%GPU_Id,kind=c_int64_t),Plan_Sym(PsiSym,ijSym),Plan_Sym(SigmaSym,ijSym), &
                                2_c_int64_t,int(mCSFs,kind=c_int64_t),int(nI,kind=c_int64_t),int(nI,kind=c_int64_t),G,H1, &
                                merge(1_c_int64_t,0_c_int64_t,ijSym == 1))
    call mma_deallocate(G)
    call mma_deallocate(H1)
  end do
  iOK = sguga_cuda_hpsi_end(Sigma,iOK)
  Done = iOK == 1
  if (.not. Done) call Fallback('sigma')
  if (Done .and. (.not. Told)) then
    write(u6,'(1X,A)') 'SGUGA: the sigma vectors are computed on the GPU'
    Told = .true.
  end if

  call mma_deallocate(JL)
  call mma_deallocate(IL)
  call mma_deallocate(PJ)
  call mma_deallocate(PI)
  call mma_deallocate(L2Orb)
# else
# include "macros.fh"
  unused_var(SGS)
  unused_var(CIS)
  unused_var(EXS)
  unused_var(Psi)
  unused_var(PsiSym)
  unused_var(Sigma)
  unused_var(TUVX_Tri)
  unused_var(TU_Tri)
# endif

end subroutine SG_GPU_H_Psi_RAS

!> H|Psi> for an operator of symmetry iOp on the GPU, the algorithm of
!> sg_h_op_core (MCLR: sg_h_psi_op, sg_h_psi_sq): per symmetry iT of the
!> first pairs p = (k,l), D(:,p) = E_kl|Psi> for the ordered pairs of
!> symmetry iT (the items of the split plans on vectors of symmetry PsiSym:
!> E_kl for k >= l, then E_lk, empty for k = l), W = D G^T with G(q,p) the
!> coefficient of E_q E_p there, Sigma += E_q W(:,q) for the ordered pairs q
!> of symmetry iT x iOp (the split plans on vectors of the symmetry of D),
!> and Sigma += sum_p F(p) D(:,p) for iT = iOp. F(nL,nL): the one-body part
!> of sg_h_op_core (with its commutators), G2 and nL as there. Sigma: only
!> its first nCSF(Mul(PsiSym,iOp)) elements are set. Done as in SG_GPU_H_Psi.
subroutine SG_GPU_H_Op(SGS,CIS,EXS,nPsi,Psi,PsiSym,nSig,Sigma,iOp,nL,F,n2,G2,Done)

  type(SGStruct), intent(in) :: SGS
  type(CIStruct), intent(in) :: CIS
  type(EXStruct), intent(inout) :: EXS
  integer(kind=iwp), intent(in) :: nPsi, PsiSym, nSig, iOp, nL, n2
  real(kind=wp), intent(in) :: Psi(nPsi), F(nL,nL), G2(n2)
  real(kind=wp), intent(inout) :: Sigma(nSig)
  logical(kind=iwp), intent(out) :: Done
# ifdef _CUDA_BLAS_
  integer(kind=iwp) :: i, iLev, iS, iT, j, jLev, k, l, mCSFs, MidSym, nIP, nIQ, nP, nQ, p, q, SigSym
  integer(kind=c_int64_t) :: iOK
  real(kind=wp) :: V
  integer(kind=iwp), allocatable :: IL(:), JL(:), KL(:), LL(:), PI(:), PJ(:), QI(:), QJ(:)
  real(kind=wp), allocatable :: G(:,:), H1(:)
# endif

  Done = .false.
# ifdef _CUDA_BLAS_
  SigSym = MUL(PsiSym,iOp)
  if ((.not. GPU_On) .or. (CIS%nCSF(PsiSym) < Min_CSF) .or. (CIS%nCSF(SigSym) == 0)) return
  if ((nPsi < CIS%nCSF(PsiSym)) .or. (nSig < CIS%nCSF(SigSym))) return
  if (EXS%GPU_Id == 0) then
    Last_Id = Last_Id+1
    EXS%GPU_Id = Last_Id
  end if

  call mma_allocate(PI,max(1,nTri_Elem(nL)),Label='PI_GPU')
  call mma_allocate(PJ,max(1,nTri_Elem(nL)),Label='PJ_GPU')
  call mma_allocate(QI,max(1,nTri_Elem(nL)),Label='QI_GPU')
  call mma_allocate(QJ,max(1,nTri_Elem(nL)),Label='QJ_GPU')
  call mma_allocate(KL,max(1,2*nTri_Elem(nL)),Label='KL_GPU')
  call mma_allocate(LL,max(1,2*nTri_Elem(nL)),Label='LL_GPU')
  call mma_allocate(IL,max(1,2*nTri_Elem(nL)),Label='IL_GPU')
  call mma_allocate(JL,max(1,2*nTri_Elem(nL)),Label='JL_GPU')

  iOK = sguga_cuda_hpsi_begin(Psi,int(CIS%nCSF(PsiSym),kind=c_int64_t),int(CIS%nCSF(SigSym),kind=c_int64_t))
  do iT=1,SGS%nSym
    if (iOK /= 1) exit
    iS = MUL(iT,iOp)
    MidSym = MUL(PsiSym,iT)
    mCSFs = CIS%nCSF(MidSym)
    if (mCSFs == 0) cycle
    ! the level pairs k >= l of symmetry iT and i >= j of symmetry iS
    nP = 0
    nQ = 0
    do iLev=1,nL
      do jLev=1,iLev
        if (MUL(SGS%ISM(iLev),SGS%ISM(jLev)) == iT) then
          nP = nP+1
          PI(nP) = iLev
          PJ(nP) = jLev
        end if
        if (MUL(SGS%ISM(iLev),SGS%ISM(jLev)) == iS) then
          nQ = nQ+1
          QI(nQ) = iLev
          QJ(nQ) = jLev
        end if
      end do
    end do
    if ((nP == 0) .or. (nQ == 0)) cycle
    call Get_Plan(SGS,CIS,EXS,PsiSym,iT,nP,PI,PJ,.true.,iOK)
    if (iOK == 1) call Get_Plan(SGS,CIS,EXS,MidSym,iS,nQ,QI,QJ,.true.,iOK)
    if (iOK /= 1) exit
    ! the ordered pair of every item (0: the empty items)
    nIP = 2*nP
    nIQ = 2*nQ
    do p=1,nP
      KL(p) = PI(p)
      LL(p) = PJ(p)
      KL(nP+p) = PJ(p)
      LL(nP+p) = PI(p)
      if (PI(p) == PJ(p)) KL(nP+p) = 0
    end do
    do q=1,nQ
      IL(q) = QI(q)
      JL(q) = QJ(q)
      IL(nQ+q) = QJ(q)
      JL(nQ+q) = QI(q)
      if (QI(q) == QJ(q)) IL(nQ+q) = 0
    end do
    ! G(q,p): the coefficient of E_q E_p (as in sg_h_op_core)
    call mma_allocate(G,nIQ,nIP,Label='G_GPU')
    call mma_allocate(H1,nIP,Label='H1_GPU')
    G(:,:) = Zero
    H1(:) = Zero
    do p=1,nIP
      k = KL(p)
      if (k == 0) cycle
      l = LL(p)
      do q=1,nIQ
        i = IL(q)
        if (i == 0) cycle
        j = JL(q)
        V = Zero
        if ((k <= l) .or. (i >= j)) V = V+Half*G2(iTri((j-1)*nL+i,(l-1)*nL+k))
        if (.not. ((i <= j) .or. (k >= l))) V = V+Half*G2(iTri((l-1)*nL+k,(j-1)*nL+i))
        G(q,p) = V
      end do
      if (iT == iOp) H1(p) = F(k,l)
    end do
    iOK = sguga_cuda_hpsi_block(int(EXS%GPU_Id,kind=c_int64_t),Plan_Sym(PsiSym,iT),Plan_Sym(MidSym,iS),2_c_int64_t, &
                                int(mCSFs,kind=c_int64_t),int(nIP,kind=c_int64_t),int(nIQ,kind=c_int64_t),G,H1, &
                                merge(1_c_int64_t,0_c_int64_t,iT == iOp))
    call mma_deallocate(G)
    call mma_deallocate(H1)
  end do
  iOK = sguga_cuda_hpsi_end(Sigma,iOK)
  Done = iOK == 1
  if (.not. Done) call Fallback('sigma')
  if (Done .and. (.not. Told_Op)) then
    write(u6,'(1X,A)') 'SGUGA: the sigma vectors of the response (MCLR) are computed on the GPU'
    Told_Op = .true.
  end if

  call mma_deallocate(JL)
  call mma_deallocate(IL)
  call mma_deallocate(LL)
  call mma_deallocate(KL)
  call mma_deallocate(QJ)
  call mma_deallocate(QI)
  call mma_deallocate(PJ)
  call mma_deallocate(PI)
# else
# include "macros.fh"
  unused_var(SGS)
  unused_var(CIS)
  unused_var(EXS)
  unused_var(Psi)
  unused_var(PsiSym)
  unused_var(Sigma)
  unused_var(iOp)
  unused_var(F)
  unused_var(G2)
# endif

end subroutine SG_GPU_H_Op

!> The intermediates of sg_trans_two_pdm on the GPU: Rho1(i,l) = Bra.(E_il
!> Ket) and M(ij,kl) = (E_ji Bra).(E_kl Ket) (square pair indices ij =
!> (j-1)*nL+i, in level order) for the pairs ij of every symmetry iS and kl of
!> iS x OpSym, as there (all other elements zero). Per symmetry iS: the split
!> plans of the level pairs of symmetry iS on Bra (X, items E_ab: column ij =
!> (a-1)*nL+b) and of OpSym x iS on Ket (Y, items E_kl), M = X^T Y. Rho1 and
!> M must be zero on entry (only the elements above are set). X and Y are not
!> chunked: larger cases (X and Y beyond the device memory) run on the CPU.
!> Done = .false.: nothing was computed (Rho1 and M may be partly set).
subroutine SG_GPU_Trans_Two_PDM(SGS,CIS,EXS,nBra,Bra,BraSym,nKet,Ket,KetSym,nL,Rho1,M,Done)

  type(SGStruct), intent(in) :: SGS
  type(CIStruct), intent(in) :: CIS
  type(EXStruct), intent(inout) :: EXS
  integer(kind=iwp), intent(in) :: nBra, BraSym, nKet, KetSym, nL
  real(kind=wp), intent(in) :: Bra(nBra), Ket(nKet)
  real(kind=wp), intent(inout) :: Rho1(nL,nL), M(nL*nL,nL*nL)
  logical(kind=iwp), intent(out) :: Done
# ifdef _CUDA_BLAS_
  integer(kind=iwp) :: iLev, iS, iT, jLev, MidSym, nIX, nIY, nX, nY, OpSym, p, q
  integer(kind=c_int64_t) :: iOK
  integer(kind=iwp), allocatable :: IX(:), IY(:), JX(:), JY(:), PI(:), PJ(:), QI(:), QJ(:)
  real(kind=wp), allocatable :: G(:,:), R1(:)
# endif

  Done = .false.
# ifdef _CUDA_BLAS_
  if ((.not. GPU_On) .or. (max(CIS%nCSF(BraSym),CIS%nCSF(KetSym)) < Min_CSF)) return
  if ((CIS%nCSF(BraSym) == 0) .or. (CIS%nCSF(KetSym) == 0)) return
  if ((nBra < CIS%nCSF(BraSym)) .or. (nKet < CIS%nCSF(KetSym))) return
  if (EXS%GPU_Id == 0) then
    Last_Id = Last_Id+1
    EXS%GPU_Id = Last_Id
  end if
  OpSym = MUL(BraSym,KetSym)

  call mma_allocate(PI,max(1,nTri_Elem(nL)),Label='PI_GPU')
  call mma_allocate(PJ,max(1,nTri_Elem(nL)),Label='PJ_GPU')
  call mma_allocate(QI,max(1,nTri_Elem(nL)),Label='QI_GPU')
  call mma_allocate(QJ,max(1,nTri_Elem(nL)),Label='QJ_GPU')
  call mma_allocate(IX,max(1,2*nTri_Elem(nL)),Label='IX_GPU')
  call mma_allocate(JX,max(1,2*nTri_Elem(nL)),Label='JX_GPU')
  call mma_allocate(IY,max(1,2*nTri_Elem(nL)),Label='IY_GPU')
  call mma_allocate(JY,max(1,2*nTri_Elem(nL)),Label='JY_GPU')

  iOK = sguga_cuda_trans_begin(Bra,int(CIS%nCSF(BraSym),kind=c_int64_t),Ket,int(CIS%nCSF(KetSym),kind=c_int64_t))
  do iS=1,SGS%nSym
    if (iOK /= 1) exit
    iT = MUL(iS,OpSym)
    MidSym = MUL(BraSym,iS)
    if (CIS%nCSF(MidSym) == 0) cycle
    nX = 0
    nY = 0
    do iLev=1,nL
      do jLev=1,iLev
        if (MUL(SGS%ISM(iLev),SGS%ISM(jLev)) == iS) then
          nX = nX+1
          PI(nX) = iLev
          PJ(nX) = jLev
        end if
        if (MUL(SGS%ISM(iLev),SGS%ISM(jLev)) == iT) then
          nY = nY+1
          QI(nY) = iLev
          QJ(nY) = jLev
        end if
      end do
    end do
    if ((nX == 0) .or. (nY == 0)) cycle
    call Get_Plan(SGS,CIS,EXS,BraSym,iS,nX,PI,PJ,.true.,iOK)
    if (iOK == 1) call Get_Plan(SGS,CIS,EXS,KetSym,iT,nY,QI,QJ,.true.,iOK)
    if (iOK /= 1) exit
    ! the ordered pair (a,b) of every item: E_ab (0: the empty items)
    nIX = 2*nX
    nIY = 2*nY
    do p=1,nX
      IX(p) = PI(p)
      JX(p) = PJ(p)
      IX(nX+p) = PJ(p)
      JX(nX+p) = PI(p)
      if (PI(p) == PJ(p)) IX(nX+p) = 0
    end do
    do q=1,nY
      IY(q) = QI(q)
      JY(q) = QJ(q)
      IY(nY+q) = QJ(q)
      JY(nY+q) = QI(q)
      if (QI(q) == QJ(q)) IY(nY+q) = 0
    end do
    call mma_allocate(G,nIX,nIY,Label='G_GPU')
    call mma_allocate(R1,nIY,Label='R1_GPU')
    iOK = sguga_cuda_trans_block(int(EXS%GPU_Id,kind=c_int64_t),Plan_Sym(BraSym,iS),Plan_Sym(KetSym,iT), &
                                 int(CIS%nCSF(MidSym),kind=c_int64_t),int(nIX,kind=c_int64_t),int(nIY,kind=c_int64_t),G, &
                                 merge(1_c_int64_t,0_c_int64_t,iS == 1),R1)
    if (iOK == 1) then
      ! X(:,p) = E_ab Bra is the column ij = (a-1)*nL+b (E_ji Bra, i = b, j = a)
      do q=1,nIY
        if (IY(q) == 0) cycle
        do p=1,nIX
          if (IX(p) == 0) cycle
          M((IX(p)-1)*nL+JX(p),(JY(q)-1)*nL+IY(q)) = G(p,q)
        end do
        if (iS == 1) Rho1(IY(q),JY(q)) = R1(q)
      end do
    end if
    call mma_deallocate(G)
    call mma_deallocate(R1)
  end do
  Done = iOK == 1
  call SG_GPU_Dens_End()
  if (.not. Done) call Fallback('transition densities')
  if (Done .and. (.not. Told_T)) then
    write(u6,'(1X,A)') 'SGUGA: the transition densities are computed on the GPU'
    Told_T = .true.
  end if

  call mma_deallocate(JY)
  call mma_deallocate(IY)
  call mma_deallocate(JX)
  call mma_deallocate(IX)
  call mma_deallocate(QJ)
  call mma_deallocate(QI)
  call mma_deallocate(PJ)
  call mma_deallocate(PI)
# else
# include "macros.fh"
  unused_var(SGS)
  unused_var(CIS)
  unused_var(EXS)
  unused_var(Bra)
  unused_var(BraSym)
  unused_var(Ket)
  unused_var(KetSym)
  unused_var(Rho1)
  unused_var(M)
# endif

end subroutine SG_GPU_Trans_Two_PDM

!> The GPU may be used (On) for CI spaces of at least nMin CSFs: set by the
!> CI library (CI_Lib_Initialize).
subroutine SG_GPU_Config(On,nMin)
  logical(kind=iwp), intent(in) :: On
  integer(kind=iwp), intent(in) :: nMin
# ifdef _CUDA_BLAS_
  GPU_On = On
  Min_CSF = nMin
# else
# include "macros.fh"
  unused_var(On)
  unused_var(nMin)
# endif
end subroutine SG_GPU_Config

!> Start the densities of Psi on the GPU: OK if the GPU takes them (then end
!> with SG_GPU_Dens_End); the conditions are those of SG_GPU_H_Psi.
subroutine SG_GPU_Dens_Begin(EXS,Psi,nCSFs,OK)
  type(EXStruct), intent(inout) :: EXS
  integer(kind=iwp), intent(in) :: nCSFs
  real(kind=wp), intent(in) :: Psi(nCSFs)
  logical(kind=iwp), intent(out) :: OK

  OK = .false.
# ifdef _CUDA_BLAS_
  if ((.not. GPU_On) .or. (nCSFs < Min_CSF)) return
  if (EXS%GPU_Id == 0) then
    Last_Id = Last_Id+1
    EXS%GPU_Id = Last_Id
  end if
  OK = sguga_cuda_hpsi_begin(Psi,int(nCSFs,kind=c_int64_t),int(nCSFs,kind=c_int64_t)) == 1
# else
# include "macros.fh"
  unused_var(EXS)
  unused_var(Psi)
# endif
end subroutine SG_GPU_Dens_Begin

!> End the densities on the GPU (SG_GPU_Dens_Begin).
subroutine SG_GPU_Dens_End()
#ifdef _CUDA_BLAS_
  integer(kind=c_int64_t) :: iOK
  real(kind=wp) :: Dum(1)
  iOK = sguga_cuda_hpsi_end(Dum,0_c_int64_t)
#endif
end subroutine SG_GPU_Dens_End

!> Work vectors on the GPU: a matrix V of nCol columns of length nRow on the
!> device (set to zero), to which SG_GPU_Work_Put, _Epq, _DMul and _Dot apply;
!> end with SG_GPU_Work_End. OK if the GPU takes the work (the conditions are
!> those of SG_GPU_H_Psi, with nRow for the size of the CI space). Every call
!> after it returns OK = .false. if the GPU could not do its part: the caller
!> then does the work on the CPU (V may be changed, but nothing else).
subroutine SG_GPU_Work_Begin(EXS,nRow,nCol,OK)
  type(EXStruct), intent(inout) :: EXS
  integer(kind=iwp), intent(in) :: nRow, nCol
  logical(kind=iwp), intent(out) :: OK

  OK = .false.
# ifdef _CUDA_BLAS_
  Work_nRow = 0
  if ((.not. GPU_On) .or. (nRow < Min_CSF) .or. (nCol < 1)) return
  if (EXS%GPU_Id == 0) then
    Last_Id = Last_Id+1
    EXS%GPU_Id = Last_Id
  end if
  OK = sguga_cuda_work_begin(int(nRow,kind=c_int64_t),int(nCol,kind=c_int64_t)) == 1
  if (OK) Work_nRow = nRow
  if (.not. OK) call Fallback('E_pq products')
  if (OK .and. (.not. Told_W)) then
    write(u6,'(A)') ' SGUGA: the E_pq products are computed on the GPU'
    Told_W = .true.
  end if
# else
# include "macros.fh"
  unused_var(EXS)
  unused_var(nRow)
  unused_var(nCol)
# endif
end subroutine SG_GPU_Work_Begin

!> V(1:n,iCol) = X (SG_GPU_Work_Begin).
subroutine SG_GPU_Work_Put(iCol,n,X,OK)
  integer(kind=iwp), intent(in) :: iCol, n
  real(kind=wp), intent(in) :: X(n)
  logical(kind=iwp), intent(out) :: OK

# ifdef _CUDA_BLAS_
  OK = sguga_cuda_work_put(int(iCol,kind=c_int64_t),int(n,kind=c_int64_t),X) == 1
# else
# include "macros.fh"
  unused_var(iCol)
  unused_var(X)
  OK = .false.
# endif
end subroutine SG_GPU_Work_Put

!> V(:,iDst+k-k1) = E_{PI(k),PJ(k)} V(:,iSrc), k = k1..k2 (SG_GPU_Work_Begin):
!> the operator list PI, PJ (nE levels each, all of symmetry ijSym) on vectors
!> of symmetry iSym, kept on the device as a plan under the label iList (>= 1).
!> The plan is recorded at the first call; every later call with the same
!> iList, iSym and ijSym must give the same list (else the run stops). The
!> columns written are set to zero first (the rows of the result symmetry
!> hold E_pq V(:,iSrc), the others zero); iSrc must not be one of them.
subroutine SG_GPU_Work_Epq(SGS,CIS,EXS,iList,iSym,ijSym,nE,PI,PJ,k1,k2,iSrc,iDst,OK)
  type(SGStruct), intent(in) :: SGS
  type(CIStruct), intent(in) :: CIS
  type(EXStruct), intent(inout) :: EXS
  integer(kind=iwp), intent(in) :: iList, iSym, ijSym, nE, PI(nE), PJ(nE), k1, k2, iSrc, iDst
  logical(kind=iwp), intent(out) :: OK

  call Work_Epq(SGS,CIS,EXS,iList,iSym,ijSym,nE,PI,PJ,k1,k2,iSrc,iDst,.false.,OK)

end subroutine SG_GPU_Work_Epq

!> V(:,iDst) += sum_{k=k1..k2} E_{PI(k),PJ(k)} V(:,iSrc+k-k1) (SG_GPU_Work_Begin):
!> the operator list as in SG_GPU_Work_Epq (the same plan under the same
!> iList, iSym, ijSym), V(:,iSrc..) of symmetry iSym; the rows of the result
!> symmetry are added to. iDst must not be one of the source columns.
subroutine SG_GPU_Work_Epq_Acc(SGS,CIS,EXS,iList,iSym,ijSym,nE,PI,PJ,k1,k2,iSrc,iDst,OK)
  type(SGStruct), intent(in) :: SGS
  type(CIStruct), intent(in) :: CIS
  type(EXStruct), intent(inout) :: EXS
  integer(kind=iwp), intent(in) :: iList, iSym, ijSym, nE, PI(nE), PJ(nE), k1, k2, iSrc, iDst
  logical(kind=iwp), intent(out) :: OK

  call Work_Epq(SGS,CIS,EXS,iList,iSym,ijSym,nE,PI,PJ,k1,k2,iSrc,iDst,.true.,OK)

end subroutine SG_GPU_Work_Epq_Acc

!> The common part of SG_GPU_Work_Epq (Acc = .false.) and SG_GPU_Work_Epq_Acc
!> (Acc = .true.): checks (an item outside the list is an error of the caller),
!> the plan of the list, the products on the device.
subroutine Work_Epq(SGS,CIS,EXS,iList,iSym,ijSym,nE,PI,PJ,k1,k2,iSrc,iDst,Acc,OK)
  type(SGStruct), intent(in) :: SGS
  type(CIStruct), intent(in) :: CIS
  type(EXStruct), intent(inout) :: EXS
  integer(kind=iwp), intent(in) :: iList, iSym, ijSym, nE, PI(nE), PJ(nE), k1, k2, iSrc, iDst
  logical(kind=iwp), intent(in) :: Acc
  logical(kind=iwp), intent(out) :: OK
# ifdef _CUDA_BLAS_
  integer(kind=iwp) :: k
  integer(kind=c_int64_t) :: iOK
# endif

  OK = .false.
# ifdef _CUDA_BLAS_
  ! an item outside the list is an error of the caller
  if ((k1 < 1) .or. (k2 > nE)) call SysAbendMsg('Work_Epq','SGUGA GPU: items outside the operator list','')
  if ((iList < 1) .or. (EXS%GPU_Id == 0)) return
  ! the vectors of both symmetries must fit in the columns (also: no work matrix, Work_nRow = 0)
  if ((CIS%NCSF(iSym) > Work_nRow) .or. (CIS%NCSF(Mul(iSym,ijSym)) > Work_nRow)) return
  if (k2 < k1) then
    OK = .true.
    return
  end if
  ! Acc: the destination is not one of the sources
  if (Acc .and. (iDst >= iSrc) .and. (iDst <= iSrc+k2-k1)) &
    call SysAbendMsg('Work_Epq','SGUGA GPU: the destination column is one of the source columns','')
  ! the plan is kept under ijSym: every operator of the list must have it
  do k=1,nE
    if (Mul(SGS%ISm(PI(k)),SGS%ISm(PJ(k))) /= ijSym) &
      call SysAbendMsg('Work_Epq','SGUGA GPU: an operator of the list is not of the symmetry given','')
  end do
  call Get_Plan(SGS,CIS,EXS,iSym,ijSym,nE,PI,PJ,.false.,iOK,2+iList)
  if (iOK == 1) then
    if (Acc) then
      iOK = sguga_cuda_work_epq_acc(int(EXS%GPU_Id,kind=c_int64_t),Plan_Sym(iSym,ijSym),int(2+iList,kind=c_int64_t), &
                                    int(k1,kind=c_int64_t),int(k2,kind=c_int64_t),int(iSrc,kind=c_int64_t), &
                                    int(iDst,kind=c_int64_t))
    else
      iOK = sguga_cuda_work_epq(int(EXS%GPU_Id,kind=c_int64_t),Plan_Sym(iSym,ijSym),int(2+iList,kind=c_int64_t), &
                                int(k1,kind=c_int64_t),int(k2,kind=c_int64_t),int(iSrc,kind=c_int64_t), &
                                int(iDst,kind=c_int64_t))
    end if
  end if
  OK = iOK == 1
  if (.not. OK) call Fallback('E_pq products')
# else
# include "macros.fh"
  unused_var(SGS)
  unused_var(CIS)
  unused_var(EXS)
  unused_var(iList)
  unused_var(iSym)
  unused_var(ijSym)
  unused_var(PI)
  unused_var(PJ)
  unused_var(k1)
  unused_var(k2)
  unused_var(iSrc)
  unused_var(iDst)
  unused_var(Acc)
# endif
end subroutine Work_Epq

!> V(1:n,iC:iC+nC-1) = Beta V(1:n,iC:iC+nC-1) + V(1:n,iA:iA+k-1) op(M)
!> (SG_GPU_Work_Begin): op(M) = M (k x nC) for TransM = .false., M^T (M of
!> nC x k) for TransM = .true., M on the host with leading dimension ldM; k = 0:
!> only the scaling by Beta (Beta = 0: set to zero; pass TransM = .true. there,
!> so that M is of size zero). The columns iC.. must not overlap the columns
!> iA.. .
subroutine SG_GPU_Work_Gemm(n,iA,k,TransM,M,ldM,nC,Beta,iC,OK)
  integer(kind=iwp), intent(in) :: n, iA, k, ldM, nC, iC
  logical(kind=iwp), intent(in) :: TransM
  real(kind=wp), intent(in) :: M(ldM,merge(k,nC,TransM)), Beta
  logical(kind=iwp), intent(out) :: OK

# ifdef _CUDA_BLAS_
  if ((k > 0) .and. (iC < iA+k) .and. (iA < iC+nC)) &
    call SysAbendMsg('SG_GPU_Work_Gemm','SGUGA GPU: the columns of the product overlap the columns of the factor','')
  OK = sguga_cuda_work_gemm(int(n,kind=c_int64_t),int(iA,kind=c_int64_t),int(k,kind=c_int64_t), &
                            merge(1_c_int64_t,0_c_int64_t,TransM),M,int(ldM,kind=c_int64_t),int(nC,kind=c_int64_t),Beta, &
                            int(iC,kind=c_int64_t)) == 1
  if (.not. OK) call Fallback('E_pq products')
# else
# include "macros.fh"
  unused_var(n)
  unused_var(iA)
  unused_var(k)
  unused_var(TransM)
  unused_var(M)
  unused_var(Beta)
  unused_var(iC)
  OK = .false.
# endif
end subroutine SG_GPU_Work_Gemm

!> X = V(1:n,iCol) (SG_GPU_Work_Begin).
subroutine SG_GPU_Work_Get(iCol,n,X,OK)
  integer(kind=iwp), intent(in) :: iCol, n
  real(kind=wp), intent(inout) :: X(n)
  logical(kind=iwp), intent(out) :: OK

# ifdef _CUDA_BLAS_
  OK = sguga_cuda_work_get(int(iCol,kind=c_int64_t),int(n,kind=c_int64_t),X) == 1
  if (.not. OK) call Fallback('E_pq products')
# else
# include "macros.fh"
  unused_var(iCol)
  unused_var(X)
  OK = .false.
# endif
end subroutine SG_GPU_Work_Get

!> V(1:n,iDst+j) = (V(1:n,iDiag)-Shift(j+1)) V(1:n,iSrc+j), j = 0..nCol-1
!> (SG_GPU_Work_Begin; iSrc = iDst or the columns apart).
subroutine SG_GPU_Work_DMul(iDiag,n,nCol,iSrc,iDst,Shift,OK)
  integer(kind=iwp), intent(in) :: iDiag, n, nCol, iSrc, iDst
  real(kind=wp), intent(in) :: Shift(nCol)
  logical(kind=iwp), intent(out) :: OK

# ifdef _CUDA_BLAS_
  OK = sguga_cuda_work_dmul(int(iDiag,kind=c_int64_t),int(n,kind=c_int64_t),int(nCol,kind=c_int64_t),int(iSrc,kind=c_int64_t), &
                            int(iDst,kind=c_int64_t),Shift) == 1
  if (.not. OK) call Fallback('E_pq products')
# else
# include "macros.fh"
  unused_var(iDiag)
  unused_var(n)
  unused_var(iSrc)
  unused_var(iDst)
  unused_var(Shift)
  OK = .false.
# endif
end subroutine SG_GPU_Work_DMul

!> R(1:nA,1:nB) = V(1:n,iA:iA+nA-1)^T V(1:n,iB:iB+nB-1) (SG_GPU_Work_Begin).
subroutine SG_GPU_Work_Dot(n,iA,nA,iB,nB,R,ldR,OK)
  integer(kind=iwp), intent(in) :: n, iA, nA, iB, nB, ldR
  real(kind=wp), intent(inout) :: R(ldR,nB)
  logical(kind=iwp), intent(out) :: OK

# ifdef _CUDA_BLAS_
  OK = sguga_cuda_work_dot(int(n,kind=c_int64_t),int(iA,kind=c_int64_t),int(nA,kind=c_int64_t),int(iB,kind=c_int64_t), &
                           int(nB,kind=c_int64_t),R,int(ldR,kind=c_int64_t)) == 1
  if (.not. OK) call Fallback('E_pq products')
# else
# include "macros.fh"
  unused_var(n)
  unused_var(iA)
  unused_var(nA)
  unused_var(iB)
  unused_var(R)
  OK = .false.
# endif
end subroutine SG_GPU_Work_Dot

!> Free the work vectors (SG_GPU_Work_Begin); the plans stay on the device
!> until SG_Free or a new coupling table (sguga_cuda_release).
subroutine SG_GPU_Work_End()
#ifdef _CUDA_BLAS_
  Work_nRow = 0
  call sguga_cuda_work_end()
#endif
end subroutine SG_GPU_Work_End

!> For the pairs p = (PI(k),PJ(k)), k = 1..nP, of symmetry ijSym: the columns
!> C(:,k) = E_ij|Psi> and C(:,nP+k) = E_ji|Psi> (zero for i = j), k <= nBuild
!> resp. nP+k <= nBuild (mCSFs rows), on the GPU with Psi of SG_GPU_Dens_Begin;
!> returns S = C^T C (upper triangle, if WantS; then nBuild = 2 nP) and
!> Dv(k) = Psi.C(:,k), k = 1..nD (ijSym = 1 only). For a CAS the GPU forms
!> half of S and the rest follows from the commutators of the E_ij; these do
!> not hold for the vectors of a RAS space (restricted to the space), there
!> the GPU forms all of S. D1(:,:): <E_ij>, by level, needed for WantS with
!> ijSym /= 1 in a CAS (with ijSym = 1 it is formed from Dv).
!> Done = .false.: nothing was computed.
subroutine SG_GPU_Gram(SGS,CIS,EXS,PsiSym,ijSym,nP,PI,PJ,mCSFs,nBuild,WantS,S,nD,Dv,Done,D1)
  type(SGStruct), intent(in) :: SGS
  type(CIStruct), intent(in) :: CIS
  type(EXStruct), intent(inout) :: EXS
  integer(kind=iwp), intent(in) :: PsiSym, ijSym, nP, PI(nP), PJ(nP), mCSFs, nBuild, nD
  logical(kind=iwp), intent(in) :: WantS
  ! S needed for WantS
  real(kind=wp), intent(inout), optional :: S(nBuild,nBuild)
  real(kind=wp), intent(inout) :: Dv(max(1,nD))
  logical(kind=iwp), intent(out) :: Done
  real(kind=wp), intent(in), optional :: D1(SGS%nLev,SGS%nLev)
# ifdef _CUDA_BLAS_
  integer(kind=c_int64_t) :: iOK
  integer(kind=iwp) :: i, j, k, l, p, q
  real(kind=wp) :: Corr, Dum(1)
  logical(kind=iwp) :: Full
  real(kind=wp), allocatable :: D(:,:)
# endif

  Done = .false.
# ifdef _CUDA_BLAS_
  Full = SGS%nRsPrt > 1
  if (WantS .and. ((nBuild /= 2*nP) .or. (.not. present(S)))) return
  if (WantS .and. (ijSym /= 1) .and. (.not. Full) .and. (.not. present(D1))) return
  call Get_Plan(SGS,CIS,EXS,PsiSym,ijSym,nP,PI,PJ,.true.,iOK)
  if (iOK == 1) then
    if (WantS) then
      ! RAS: all of the upper triangle of S (the fill-in below needs a complete space)
      iOK = sguga_cuda_gram(int(EXS%GPU_Id,kind=c_int64_t),Plan_Sym(PsiSym,ijSym),int(mCSFs,kind=c_int64_t), &
                            int(nBuild,kind=c_int64_t),merge(2_c_int64_t,1_c_int64_t,Full),S,int(nD,kind=c_int64_t),Dv)
    else
      iOK = sguga_cuda_gram(int(EXS%GPU_Id,kind=c_int64_t),Plan_Sym(PsiSym,ijSym),int(mCSFs,kind=c_int64_t), &
                            int(nBuild,kind=c_int64_t),0_c_int64_t,Dum,int(nD,kind=c_int64_t),Dv)
    end if
  end if
  Done = iOK == 1
  if (Done .and. WantS .and. (.not. Full)) then
    ! the GPU gave the upper triangles of A^T A (S(p,q), p <= q) and of A^T B
    ! (S(p,nP+q), p <= q), A(:,p) = E_ij|Psi>, B(:,p) = E_ji|Psi> (stored zero
    ! for i = j); the rest of S from the commutators, with q = (k,l):
    !   A_q.B_p = A_p.B_q - d_il <E_jk> + d_jk <E_li>  (B_q -> A_q for k = l)
    !   B_p.B_q = A_p.A_q + d_jl <E_ki> - d_ik <E_jl>
    ! <E_ki> is totally symmetric: D1 of the block ijSym = 1 (here: Dv)
    call mma_allocate(D,SGS%nLev,SGS%nLev,Label='GPU_D1')
    if (ijSym == 1) then
      D(:,:) = Zero
      do p=1,nP
        D(PI(p),PJ(p)) = Dv(p)
        D(PJ(p),PI(p)) = Dv(p)
      end do
    else
      D(:,:) = D1(:,:)
    end if
    do q=1,nP
      k = PI(q)
      l = PJ(q)
      do p=1,q
        i = PI(p)
        j = PJ(p)
        if (p < q) then
          Corr = Zero
          if (i == l) Corr = Corr+D(j,k)
          if (j == k) Corr = Corr-D(l,i)
          if (i == j) then
            S(q,nP+p) = Zero
          else if (k == l) then
            S(q,nP+p) = S(p,q)-Corr
          else
            S(q,nP+p) = S(p,nP+q)-Corr
          end if
        end if
        if ((i == j) .or. (k == l)) then
          S(nP+p,nP+q) = Zero
        else
          Corr = Zero
          if (j == l) Corr = Corr+D(k,i)
          if (i == k) Corr = Corr-D(j,l)
          S(nP+p,nP+q) = S(p,q)+Corr
        end if
      end do
    end do
    call mma_deallocate(D)
  end if
  if (.not. Done) call Fallback('densities')
  if (Done .and. (.not. Told_D)) then
    write(u6,'(A)') ' SGUGA: the densities are computed on the GPU'
    Told_D = .true.
  end if
# else
# include "macros.fh"
  unused_var(SGS)
  unused_var(CIS)
  unused_var(EXS)
  unused_var(PsiSym)
  unused_var(ijSym)
  unused_var(PI)
  unused_var(PJ)
  unused_var(mCSFs)
  unused_var(WantS)
  unused_var(nBuild)
  unused_opt(S)
  unused_var(nD)
  unused_opt(D1)
  unused_var(Dv(1))
# endif
end subroutine SG_GPU_Gram

#ifdef _CUDA_BLAS_
!> The label of the plan of S_p (pairs of symmetry ijSym) on vectors of symmetry iSym
!> (unique for at most 8 irreps, D2h and its subgroups).
function Plan_Sym(iSym,ijSym) result(iKey)
  integer(kind=iwp), intent(in) :: iSym, ijSym
  integer(kind=c_int64_t) :: iKey
  iKey = int(8*(iSym-1)+ijSym,kind=c_int64_t)
end function Plan_Sym

!> Report (once) that work the GPU was to do is done on the CPU: a fallback
!> must not go unnoticed (the results are the same, only slower).
subroutine Fallback(What)
  character(len=*), intent(in) :: What
  if (Told_F) return
  write(u6,'(1X,3A)') 'SGUGA: the GPU could not do the ',What,'; they are computed on the CPU'
  Told_F = .true.
end subroutine Fallback

!> Make sure the plan of S_p, p = (PI(k),PJ(k)), k = 1..nP, on vectors of
!> symmetry iSym is on the device (phase 1, item k: S_p = E_ij + E_ji), or with
!> Split the plan of E_ij (item k) and E_ji (item nP+k) separately (phase 2):
!> record it from SG_Epq_Psi if it is not. The plans are kept by (graph,
!> iSym, ijSym, phase), not by the pair list: every caller must list the
!> pairs of symmetry ijSym in the same order, i >= j with i outer (as all
!> callers do). A fingerprint of the pair list is kept with the plan: a
!> caller with another list stops the run (it would get wrong items).
!> With Phase (>= 3, SG_GPU_Work_Epq): item k is E_{PI(k),PJ(k)} as listed
!> (Split not used), kept under that phase.
subroutine Get_Plan(SGS,CIS,EXS,iSym,ijSym,nP,PI,PJ,Split,iOK,Phase)
  type(SGStruct), intent(in) :: SGS
  type(CIStruct), intent(in) :: CIS
  type(EXStruct), intent(inout) :: EXS
  integer(kind=iwp), intent(in) :: iSym, ijSym, nP, PI(nP), PJ(nP)
  logical(kind=iwp), intent(in) :: Split
  integer(kind=c_int64_t), intent(out) :: iOK
  integer(kind=iwp), intent(in), optional :: Phase
  integer(kind=iwp) :: k, nItem
  integer(kind=c_int64_t) :: iFP, iKey, iPhase
  integer(kind=c_int64_t), allocatable :: IC(:,:), RI(:,:)
  integer(kind=c_int64_t), parameter :: FP_Mod = 2147483647_c_int64_t

  iKey = Plan_Sym(iSym,ijSym)
  iPhase = merge(2_c_int64_t,1_c_int64_t,Split)
  if (present(Phase)) then
    ! the listed plans never take the places of the plans of S_p (1) and E_ij, E_ji (2)
    if (Phase < 3) call SysAbendMsg('Get_Plan','SGUGA GPU: a listed plan needs a phase >= 3','')
    iPhase = int(Phase,kind=c_int64_t)
  end if
  ! the fingerprint of the pair list (below 2^31 at every step: no overflow)
  iFP = int(nP,kind=c_int64_t)
  do k=1,nP
    iFP = mod(iFP*131_c_int64_t+int(PI(k),kind=c_int64_t)*1031_c_int64_t+int(PJ(k),kind=c_int64_t),FP_Mod)
  end do
  iOK = sguga_cuda_plan_find(int(EXS%GPU_Id,kind=c_int64_t),iKey,iPhase,iFP)
  if (iOK == 2) call SysAbendMsg('Get_Plan','SGUGA GPU: a plan was asked for with another pair list','')
  if (iOK == 1) return
  call SG_Rec_Plan(SGS,CIS,EXS,iSym,nP,PI,PJ,Split,nItem,Listed=present(Phase))
  ! to the device (the coupling table as it is after the recording)
  call mma_allocate(RI,SG_Rec_nI,max(1,SG_Rec_n),Label='SG_Rec_RI')
  call mma_allocate(IC,3,max(1,EXS%nICoup),Label='SG_Rec_IC')
  do k=1,SG_Rec_n
    RI(:,k) = int(SG_Rec_I(:,k),kind=c_int64_t)
  end do
  IC(:,1:EXS%nICoup) = int(EXS%ICoup(:,1:EXS%nICoup),kind=c_int64_t)
  iOK = sguga_cuda_plan_store(int(EXS%GPU_Id,kind=c_int64_t),iKey,iPhase,int(SG_Rec_n,kind=c_int64_t),RI,SG_Rec_R, &
                              int(SG_Rec_nF,kind=c_int64_t),SG_Rec_F,IC,int(EXS%nICoup,kind=c_int64_t),EXS%VTab, &
                              int(size(EXS%VTab,kind=iwp),kind=c_int64_t),int(nItem,kind=c_int64_t),iFP)
  call mma_deallocate(IC)
  call mma_deallocate(RI)
  call SG_Rec_End(.true.)

end subroutine Get_Plan
#endif

!> Record the plan of S_p, p = (PI(k),PJ(k)), k = 1..nP, on vectors of
!> symmetry iSym (item k: S_p = E_ij + E_ji), or with Split of E_ij (item k)
!> and E_ji (item nP+k); nItem items. The plan stays in SGUGA_GPU_Rec until
!> SG_Rec_End(.true.). With Listed: item k is E_{PI(k),PJ(k)} (nItem = nP; Split
!> not used).
subroutine SG_Rec_Plan(SGS,CIS,EXS,iSym,nP,PI,PJ,Split,nItem,Listed)
  type(SGStruct), intent(in) :: SGS
  type(CIStruct), intent(in) :: CIS
  type(EXStruct), intent(inout) :: EXS
  integer(kind=iwp), intent(in) :: iSym, nP, PI(nP), PJ(nP)
  logical(kind=iwp), intent(in) :: Split
  integer(kind=iwp), intent(out) :: nItem
  logical(kind=iwp), intent(in), optional :: Listed
  integer(kind=iwp) :: p
  real(kind=wp) :: Dum(1)
  logical(kind=iwp) :: As_Listed

  ! SG_Epq_Psi only appends the operations (the vectors are not used)
  Dum(1) = Zero
  As_Listed = .false.
  if (present(Listed)) As_Listed = Listed
  call SG_Rec_Begin()
  if (As_Listed) then
    nItem = nP
    do p=1,nP
      SG_Rec_Item = p
      call SG_Epq_Psi(SGS,CIS,EXS,PI(p),PJ(p),One,iSym,Dum,Dum,CI_Tag=SG_No_Reuse)
    end do
  else if (Split) then
    nItem = 2*nP
    do p=1,nP
      SG_Rec_Item = p
      call SG_Epq_Psi(SGS,CIS,EXS,PI(p),PJ(p),One,iSym,Dum,Dum,CI_Tag=SG_No_Reuse)
    end do
    do p=1,nP
      SG_Rec_Item = nP+p
      if (PI(p) /= PJ(p)) call SG_Epq_Psi(SGS,CIS,EXS,PJ(p),PI(p),One,iSym,Dum,Dum,CI_Tag=SG_No_Reuse)
    end do
  else
    nItem = nP
    do p=1,nP
      SG_Rec_Item = p
      call SG_Epq_Psi(SGS,CIS,EXS,PI(p),PJ(p),One,iSym,Dum,Dum,CI_Tag=SG_No_Reuse)
      if (PI(p) /= PJ(p)) call SG_Epq_Psi(SGS,CIS,EXS,PJ(p),PI(p),One,iSym,Dum,Dum,CI_Tag=SG_No_Reuse)
    end do
  end if
  call SG_Rec_End(.false.)

end subroutine SG_Rec_Plan

!> Check of the plans without a GPU: the plans of S_p (sigma) and of E_ij,
!> E_ji (densities) of every pair symmetry, recorded from SG_Epq_Psi and
!> executed on the CPU (SG_Rec_Replay), against SG_Epq_Psi on an arbitrary
!> vector of every symmetry. dMax: the largest absolute difference; nTest
!> the number of plans checked (0: the CI space is too large, MxCSF).
subroutine SG_Check_Rec_Replay(SGS,CIS,EXS,dMax,nTest)
  type(SGStruct), intent(in) :: SGS
  type(CIStruct), intent(in) :: CIS
  type(EXStruct), intent(inout) :: EXS
  real(kind=wp), intent(out) :: dMax
  integer(kind=iwp), intent(out) :: nTest
  integer(kind=iwp) :: i, ijSym, iOrb, iSplit, iSym, Item, jOrb, mCSFs, nItem, nOrb, nP, nPsi, p
  logical(kind=iwp) :: Bad, OK, Split
  integer(kind=iwp), allocatable :: PI(:), PJ(:)
  real(kind=wp), allocatable :: Out(:,:), Psi(:), Ref(:)
  integer(kind=iwp), parameter :: MxCSF = 50000

  dMax = Zero
  nTest = 0
  nOrb = SGS%nLev
  if ((nOrb == 0) .or. (maxval(CIS%nCSF(1:SGS%nSym)) > MxCSF)) return
  call mma_allocate(PI,nTri_Elem(nOrb),Label='RR_PI')
  call mma_allocate(PJ,nTri_Elem(nOrb),Label='RR_PJ')
  do iSym=1,SGS%nSym
    nPsi = CIS%nCSF(iSym)
    if (nPsi == 0) cycle
    call mma_allocate(Psi,nPsi,Label='RR_Psi')
    do i=1,nPsi
      Psi(i) = sin(0.731_wp*real(i,kind=wp)+0.29_wp*real(iSym,kind=wp))
    end do
    do ijSym=1,SGS%nSym
      nP = 0
      do iOrb=1,nOrb
        do jOrb=1,iOrb
          if (Mul(SGS%ISm(iOrb),SGS%ISm(jOrb)) /= ijSym) cycle
          nP = nP+1
          PI(nP) = iOrb
          PJ(nP) = jOrb
        end do
      end do
      mCSFs = CIS%nCSF(Mul(iSym,ijSym))
      if ((nP == 0) .or. (mCSFs == 0)) cycle
      call mma_allocate(Ref,mCSFs,Label='RR_Ref')
      do iSplit=0,1
        Split = iSplit == 1
        call SG_Rec_Plan(SGS,CIS,EXS,iSym,nP,PI,PJ,Split,nItem)
        call mma_allocate(Out,mCSFs,nItem,Label='RR_Out')
        Out(:,:) = Zero
        Bad = .false.
        do Item=1,nItem
          call SG_Rec_Replay(Item,EXS%ICoup,EXS%nICoup,EXS%VTab,size(EXS%VTab,kind=iwp),Psi,nPsi,Out(:,Item),mCSFs,OK)
          Bad = Bad .or. (.not. OK)
        end do
        call SG_Rec_End(.true.)
        do Item=1,nItem
          Ref(:) = Zero
          p = Item
          if (Split .and. (Item > nP)) p = Item-nP
          if ((.not. Split) .or. (Item <= nP)) call SG_Epq_Psi(SGS,CIS,EXS,PI(p),PJ(p),One,iSym,Psi,Ref,CI_Tag=SG_No_Reuse)
          if (PI(p) /= PJ(p)) then
            if ((.not. Split) .or. (Item > nP)) call SG_Epq_Psi(SGS,CIS,EXS,PJ(p),PI(p),One,iSym,Psi,Ref,CI_Tag=SG_No_Reuse)
          end if
          dMax = max(dMax,maxval(abs(Out(:,Item)-Ref(:))))
          ! a plan that points outside the vectors or the table: a failure
          if (Bad) dMax = 1.0e99_wp
        end do
        call mma_deallocate(Out)
        nTest = nTest+1
      end do
      call mma_deallocate(Ref)
    end do
    call mma_deallocate(Psi)
  end do
  call mma_deallocate(PJ)
  call mma_deallocate(PI)

end subroutine SG_Check_Rec_Replay

end module SGUGA_Sigma_GPU
