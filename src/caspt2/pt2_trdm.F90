!***********************************************************************
! This file is part of OpenMolcas.                                     *
!                                                                      *
! OpenMolcas is free software; you can redistribute it and/or modify   *
! it under the terms of the GNU Lesser General Public License, v. 2.1. *
! OpenMolcas is distributed in the hope that it will be useful, but it *
! is provided "as is" and without any express or implied warranties.   *
! For more details see the full text of the license in the file        *
! LICENSE or in <http://www.gnu.org/licenses/>.                        *
!***********************************************************************

! Transition moments between (X)MS-CASPT2 states from the first-order
! wave functions (keyword TRDM): C1, CI references (not DMRG), all
! states (no ONLY), no gradients. Parallel (MPI): the first-order densities are
! computed on the RHS columns each process holds and summed; the small
! results (moments, AO densities, file PT2TDM) are kept on every process.
! The transition 1- and 2-RDMs come from the sigma vectors E_tu|0_J>
! (one set per state J) and E_ut|0_I> (DGEMM); for RAS references, or
! when memory is short, from MKTG3. Print level DEBUG adds checks
! against MKTG3, TRDNS1, HCOUP and a finite-field test with the RHS of
! CASPT2 (all operators).
!
! For the reference states |0_I> (the rotated ones for XMS) and their
! first-order corrections Psi1_I, the transition density to first order
!   D^IJ_pq = <0_I|E_pq|0_J> + <0_I|E_pq|Psi1_J> + <Psi1_I|E_pq|0_J>
! and the states Psi_K = sum_I Ueff(I,K) (|0_I> + Psi1_I) give
!   <K|O|L> = sum_IJ Ueff(I,K) Ueff(J,L) sum_pq O_pq D^IJ_pq
! The second term of D^IJ is TRDNS1T(bra I, ket J), computed in the
! iteration of state J (where Psi1_J is available); the third term is
! the transpose of TRDNS1T(bra J, ket I). Each piece is transformed to
! AO with the orbitals of that iteration and contracted at once with
! MLTPL 1, VELOCITY and ANGMOM, so only numbers are kept.
! P1 and P1T are kept per excitation case (A, C, D) for the analysis.
! The first-order correction of the transition densities of the final
! states, dD^KL = sum_IJ Ueff(I,K) Ueff(J,L) (X^IJ + X^JI^T) in AO
! (X^IJ = <0_I|E_pq|Psi1_J>), is written to the file PT2TDM for RASSI
! (keyword PT2D), which adds it to its own transition densities of the
! JobMix states (the zeroth-order part).
! The "mixed" moments use only the zeroth-order term (the rotated
! CASSCF states), as RASSI does with the CASPT2 energies.
! Memory (8-byte words; nB basis functions, nO non-frozen orbitals,
! n active, M CSFs, N states): kept for the whole run, XAO nB^2 N^2, the operators 9 nB^2
! (AO); per state J, 9 nB^2 (MO) + 2 nB^2 + 3 nO^2 and the sigma
! vectors M n^2 (with MKTG3 instead if more than half of the free
! memory would be needed); at the end, nB^2 N + nB^2 for the rotation.
! mma_allocate stops the run if the memory is short.
! Unsupported cases (symmetry, DMRG, ONLY, gradients) are refused at
! input (PROCINP_CASPT2).

module PT2_TrDM

use Index_Functions, only: iTri, nTri3_Elem, nTri_Elem
use BLAS_wrappers, only: ddot_, dgemm_, dgemv_
use caspt2_global, only: CMOPT2, FIMO, IDTCEX, iPrGlb, LUCIEX
use caspt2_module, only: E2CORR, IfChol, nAshT, nBas, nConf, nFro, nIsh, nOrb, nRas1T, nRas3T, nState, RHSDIRECT
use stdalloc, only: mma_allocate, mma_deallocate, mma_MaxDBLE
use Constants, only: Zero, One, Two, Three, Half, auToeV, Debye
use Definitions, only: wp, iwp, u6

implicit none
private

logical(kind=iwp) :: Do_TrDM = .false.
integer(kind=iwp), parameter :: nOp = 9
character(len=8), parameter :: Labels(3) = ['MLTPL  1','VELOCITY','ANGMOM  ']
real(kind=wp), allocatable :: Oao(:,:,:), P0(:,:,:), P1(:,:,:,:), P1T(:,:,:,:), XAO(:,:,:,:)
logical(kind=iwp) :: OpOK(nOp) = .false.

public :: Do_TrDM, TrDM_Final, TrDM_Pair

contains

subroutine TrDM_Init(nSt,nB)

  use OneDat, only: sOpSiz

  integer(kind=iwp), intent(in) :: nSt, nB
  integer(kind=iwp) :: i, iCmp, iComp, idum(1), iLab, iOp, iOpt, iRc, iSymLbl, j
  character(len=8) :: Lbl
  real(kind=wp), allocatable :: Buf(:)

  call mma_allocate(Oao,nB,nB,nOp,Label='TrDM_Oao')
  call mma_allocate(P0,nOp,nSt,nSt,Label='TrDM_P0')
  call mma_allocate(P1,nOp,nSt,nSt,3,Label='TrDM_P1')
  call mma_allocate(P1T,nOp,nSt,nSt,3,Label='TrDM_P1T')
  call mma_allocate(XAO,nB,nB,nSt,nSt,Label='TrDM_XAO')
  XAO(:,:,:,:) = Zero
  call mma_allocate(Buf,nTri_Elem(nB)+4,Label='TrDM_Buf')
  Oao(:,:,:) = Zero
  P0(:,:,:) = Zero
  P1(:,:,:,:) = Zero
  P1T(:,:,:,:) = Zero
  do iLab=1,3
    do iComp=1,3
      iOp = 3*(iLab-1)+iComp
      ! iRdOne/RdOne take label and component as intent(inout): pass copies
      Lbl = Labels(iLab)
      iCmp = iComp
      iRc = -1
      iSymLbl = 1
      call iRdOne(iRc,ibset(0,sOpSiz),Lbl,iCmp,idum,iSymLbl)
      if ((iRc /= 0) .or. (idum(1) /= nTri_Elem(nB))) cycle
      iRc = -1
      iOpt = 0
      call RdOne(iRc,iOpt,Lbl,iCmp,Buf,iSymLbl)
      if (iRc /= 0) cycle
      OpOK(iOp) = .true.
      ! VELOCITY and ANGMOM are antisymmetric, stored as the lower triangle;
      ! MLTPL includes the electron charge (-1), as in RASSI (MK_PROP)
      do i=1,nB
        do j=1,i
          if (iLab == 1) then
            Oao(i,j,iOp) = -Buf(iTri(i,j))
            Oao(j,i,iOp) = -Buf(iTri(i,j))
          else
            Oao(i,j,iOp) = Buf(iTri(i,j))
            Oao(j,i,iOp) = -Buf(iTri(i,j))
          end if
        end do
      end do
    end do
  end do
  call mma_deallocate(Buf)

end subroutine TrDM_Init

subroutine TrDM_Pair(JState)

  use CI_Lib_Core, only: CI_Lib_Epq_Psi
  use CI_Lib_Info, only: CI_Lib_Space
  use PrintLevel, only: DEBUG
  use EQSOLV, only: IVECC, IVECW, IVECX

  integer(kind=iwp), intent(in) :: JState
  integer(kind=iwp) :: I, iC, IDCI, II, iOp, IT, MaxMem, NA, nB, NF, NI, NO, nTG3
  real(kind=wp) :: HEL, OVL, OVLchk
  logical(kind=iwp) :: Chk, UseTG3
  real(kind=wp), allocatable :: C(:,:), CI(:,:), Omo(:,:,:), SK(:,:), TG1(:,:), TG1c(:,:), TG2(:,:,:,:), TG2c(:,:,:,:), TG3(:), &
                                Tmp(:,:), X(:,:), XC(:,:,:), Xref(:,:)

  ! the unsupported cases (symmetry, DMRG, ONLY, gradients) are refused in PROCINP_CASPT2
  nB = nBas(1)
  NF = nFro(1)
  NI = nIsh(1)
  NA = nAshT
  NO = nOrb(1)
  if (.not. allocated(P0)) call TrDM_Init(nState,nB)
  ! debug checks (print level DEBUG): against MKTG3, TRDNS1, HCOUP and the RHS of CASPT2 (finite field)
  Chk = (iPrGlb >= DEBUG)

  ! all reference CI vectors (rotated for XMS), in the orbitals of this group
  call mma_allocate(CI,nConf,nState,Label='TrDM_CI')
  IDCI = IDTCEX(1)
  do I=1,nState
    call DDAFILE(LUCIEX,2,CI(:,I),nConf,IDCI)
  end do

  call mma_allocate(TG1,NA,NA,Label='TrDM_TG1')
  call mma_allocate(TG2,NA,NA,NA,NA,Label='TrDM_TG2')
  ! The transition 1- and 2-RDMs from sigma vectors need the E_vx|Ket> to stay in the CI space: not for RAS
  call mma_MaxDBLE(MaxMem)
  UseTG3 = (nRas1T+nRas3T > 0) .or. (2*nConf*NA**2 > MaxMem/2)
  if (.not. UseTG3) then
    call mma_allocate(SK,nConf,NA**2,Label='TrDM_SK')
    call Sigma_Set(CI(:,JState),SK)
  end if
  if (UseTG3 .or. Chk) then
    nTG3 = max(1,nTri3_Elem(NA**2))
    call mma_allocate(TG3,nTG3,Label='TrDM_TG3')
    call mma_allocate(TG1c,NA,NA,Label='TrDM_TG1c')
    call mma_allocate(TG2c,NA,NA,NA,NA,Label='TrDM_TG2c')
  end if

  ! the operators in the MO basis of this group (all nB orbitals)
  call mma_allocate(C,nB,nB,Label='TrDM_C')
  call mma_allocate(Tmp,nB,nB,Label='TrDM_Tmp')
  call mma_allocate(Omo,nB,nB,nOp,Label='TrDM_Omo')
  C(:,:) = reshape(CMOPT2(1:nB*nB),[nB,nB])
  do iOp=1,nOp
    if (.not. OpOK(iOp)) cycle
    call dgemm_('N','N',nB,nB,nB,One,Oao(:,:,iOp),nB,C,nB,Zero,Tmp,nB)
    call dgemm_('T','N',nB,nB,nB,One,C,nB,Tmp,nB,Zero,Omo(:,:,iOp),nB)
  end do
  call mma_allocate(XC,NO,NO,3,Label='TrDM_XC')
  call mma_allocate(X,NO,NO,Label='TrDM_X')
  if (Chk) call mma_allocate(Xref,NO,NO,Label='TrDM_Xref')

  do I=1,nState
    if (UseTG3) then
      call MKTG3(CI_Lib_Space(1)%STSym,CI_Lib_Space(1)%STSym,CI(:,I),CI(:,JState),OVL,TG1,TG2,nTG3,TG3)
    else
      OVL = ddot_(nConf,CI(:,I),1,CI(:,JState),1)
      call Trans12(CI(:,I),SK,TG1,TG2)
    end if

    ! XC(:,:,iC) = <0_I|E_pq|Psi1_J>, per case
    call TRDNS1T(IVECC,TG1,TG2,NA,NO,XC)
    X(:,:) = XC(:,:,1)+XC(:,:,2)+XC(:,:,3)

    if (Chk) then
      call MKTG3(CI_Lib_Space(1)%STSym,CI_Lib_Space(1)%STSym,CI(:,I),CI(:,JState),OVLchk,TG1c,TG2c,nTG3,TG3)
      write(u6,'(1x,a,2i3,a,3es10.2)') 'TRDM check, I,J =',I,JState,': |TG1-MKTG3|, |TG2-MKTG3|, |OVL-MKTG3| =', &
                                       maxval(abs(TG1-TG1c)),maxval(abs(TG2-TG2c)),abs(OVL-OVLchk)
      if (I == JState) then
        ! the first-order density of CASPT2 (TRDNS1 stores <Psi1|E_pq|0> = X(q,p); it transforms IVECX in place)
        Xref(:,:) = Zero
        call TRDNS1(IVECX,Xref,NO*NO)
        write(u6,'(1x,a,i3,a,es10.2,a,es10.2)') 'TRDM check, state',JState,': |X - X(TRDNS1)| =', &
                                                maxval(abs(X-transpose(Xref))),', |X| =',maxval(abs(X))
        ! IVECC is the solution of this state: <0_J|H|Psi1_J> = E2 (without a shift)
        call HCOUP(IVECW,IVECC,OVLchk,TG1c,TG2c,NA,TG3,nTG3,HEL)
        write(u6,'(1x,a,i3,a,2es20.10)') 'TRDM check, state',JState,': <0|H|Psi1>, E2 =',HEL,E2CORR
      end if
    end if

    ! zeroth order, <0_I|E_pq|0_J>
    do iOp=1,nOp
      if (.not. OpOK(iOp)) cycle
      P0(iOp,I,JState) = Zero
      do II=1,NF+NI
        P0(iOp,I,JState) = P0(iOp,I,JState)+Two*OVL*Omo(II,II,iOp)
      end do
      do IT=1,NA
        P0(iOp,I,JState) = P0(iOp,I,JState)+sum(TG1(IT,:)*Omo(NF+NI+IT,NF+NI+1:NF+NI+NA,iOp))
      end do
      ! first order, per case: P1 = sum_pq O_pq X_pq, P1T = sum_pq O_qp X_pq
      do iC=1,3
        P1(iOp,I,JState,iC) = sum(Omo(NF+1:NF+NO,NF+1:NF+NO,iOp)*XC(:,:,iC))
        P1T(iOp,I,JState,iC) = sum(transpose(Omo(NF+1:NF+NO,NF+1:NF+NO,iOp))*XC(:,:,iC))
      end do
    end do
    ! the first-order transition density in AO, C_O X C_O^T
    call dgemm_('N','N',nB,NO,NO,One,C(1,NF+1),nB,X,NO,Zero,Tmp,nB)
    call dgemm_('N','T',nB,nB,NO,One,Tmp,nB,C(1,NF+1),nB,Zero,XAO(:,:,I,JState),nB)
  end do

  if (Chk) call FF_Check()

  call mma_deallocate(CI)
  call mma_deallocate(TG1)
  call mma_deallocate(TG2)
  call mma_deallocate(SK,safe='*')
  call mma_deallocate(TG3,safe='*')
  call mma_deallocate(TG1c,safe='*')
  call mma_deallocate(TG2c,safe='*')
  call mma_deallocate(Xref,safe='*')
  call mma_deallocate(C)
  call mma_deallocate(Tmp)
  call mma_deallocate(Omo)
  call mma_deallocate(XC)
  call mma_deallocate(X)

  contains

  ! SK(:,t+NA*(u-1)) = E_tu |CIK>
  subroutine Sigma_Set(CIK,S)
    real(kind=wp), intent(in) :: CIK(nConf)
    real(kind=wp), intent(out) :: S(nConf,NA,NA)
    integer(kind=iwp) :: LT, LU
    S(:,:,:) = Zero
    do LU=1,CI_Lib_Space(1)%nLev
      do LT=1,CI_Lib_Space(1)%nLev
        call CI_Lib_Epq_Psi(1,LT,LU,One,CI_Lib_Space(1)%STSym,CIK,S(:,CI_Lib_Space(1)%L2Act(LT),CI_Lib_Space(1)%L2Act(LU)))
      end do
    end do
  end subroutine Sigma_Set

  ! Transition densities between bra CIB and the ket of the sigma vectors S (CAS):
  !   T1(t,x) = <B|E_tx|K>,  <B|E_tu E_vx|K> = <E_ut B|E_vx K>,  T2(t,u,v,x) = <B|E_tu E_vx|K> - d_uv T1(t,x)
  ! In parallel, each process forms the bra sigma vectors of its share of the pairs (t,u).
  subroutine Trans12(CIB,S,T1,T2)
#   ifdef _MOLCAS_MPP_
    use Para_Info, only: Is_Real_Par
    use GA_Wrapper, only: GA_NNodes, GA_NodeId
#   endif
    real(kind=wp), intent(in) :: CIB(nConf), S(nConf,NA*NA)
    real(kind=wp), intent(out) :: T1(NA,NA), T2(NA*NA,NA*NA)
    integer(kind=iwp) :: iCol, IU, IV, LT, LU, MyRank, nLoc, nProcs
    integer(kind=iwp), allocatable :: Cols(:)
    real(kind=wp), allocatable :: G(:,:), SB(:,:)
    MyRank = 0
    nProcs = 1
#   ifdef _MOLCAS_MPP_
    if (Is_Real_Par()) then
      MyRank = GA_NodeId()
      nProcs = GA_NNodes()
    end if
#   endif
    call dgemv_('T',nConf,NA*NA,One,S,nConf,CIB,1,Zero,T1,1)
    call mma_allocate(Cols,NA*NA,Label='TrDM_Cols')
    nLoc = 0
    do iCol=1,NA*NA
      if (mod(iCol-1,nProcs) /= MyRank) cycle
      nLoc = nLoc+1
      Cols(nLoc) = iCol
    end do
    T2(:,:) = Zero
    if (nLoc > 0) then
      call mma_allocate(SB,nConf,nLoc,Label='TrDM_SB')
      call mma_allocate(G,nLoc,NA*NA,Label='TrDM_G')
      SB(:,:) = Zero
      do LU=1,CI_Lib_Space(1)%nLev
        do LT=1,CI_Lib_Space(1)%nLev
          ! column of the pair (t,u) is t+NA*(u-1); its bra sigma vector is E_ut |B>
          iCol = CI_Lib_Space(1)%L2Act(LT)+NA*(CI_Lib_Space(1)%L2Act(LU)-1)
          do IV=1,nLoc
            if (Cols(IV) == iCol) call CI_Lib_Epq_Psi(1,LU,LT,One,CI_Lib_Space(1)%STSym,CIB,SB(:,IV))
          end do
        end do
      end do
      call dgemm_('T','N',nLoc,NA*NA,nConf,One,SB,nConf,S,nConf,Zero,G,nLoc)
      do IV=1,nLoc
        T2(Cols(IV),:) = G(IV,:)
      end do
      call mma_deallocate(SB)
      call mma_deallocate(G)
    end if
    call mma_deallocate(Cols)
    call GADGOP(T2,NA**4,'+')
    ! normal ordering: E_tu E_vx = e_tuvx + d_uv E_tx
    do IU=1,NA
      do LT=1,NA
        ! T2(t,u,u,x) = T2(t,u,u,x) - T1(t,x)
        do LU=1,NA
          T2(LT+NA*(IU-1),IU+NA*(LU-1)) = T2(LT+NA*(IU-1),IU+NA*(LU-1))-T1(LT,LU)
        end do
      end do
    end do
  end subroutine Trans12

  subroutine FF_Check()
    integer(kind=iwp) :: I, iCo, IP, IQ, K
    real(kind=wp) :: Ana, H0v(nState), Hp(nState)
    real(kind=wp), allocatable :: FSav(:)

    call mma_allocate(FSav,size(FIMO,kind=iwp),Label='TrDM_FSav')
    FSav(:) = FIMO(:)
    ! unperturbed couplings (W rebuilt, as a check that the rebuild reproduces IVECW)
    call Build_W()
    call Couplings(H0v)
    ! FIMO holds the lower triangle O(p,q), p >= q: the RHS uses O(t,i), O(a,t), O(a,i) as the coefficient of
    ! the de-excitation E_qp in <0_I|O|Psi1_J>, i.e. sum O(q,p) X(p,q) = P1T (= P1 for MLTPL, -P1 for VELOCITY, ANGMOM)
    do iCo=1,nOp
      if (.not. OpOK(iCo)) cycle
      FIMO(:) = FSav(:)
      do IP=1,NO
        do IQ=1,IP
          K = iTri(IP,IQ)
          FIMO(K) = FIMO(K)+Omo(NF+IP,NF+IQ,iCo)
        end do
      end do
      call Build_W()
      call Couplings(Hp)
      do I=1,nState
        Ana = sum(P1T(iCo,I,JState,:))
        write(u6,'(1x,a,i2,2i3,a,2es20.10,a,es10.2)') 'TRDM FF check, op, I, J =',iCo,I,JState, &
                                                      ': dHeff, P1:',Hp(I)-H0v(I),Ana,', diff',Hp(I)-H0v(I)-Ana
      end do
    end do
    FIMO(:) = FSav(:)
    call Build_W()
    call mma_deallocate(FSav)
  end subroutine FF_Check

  subroutine Build_W()
    use ChoCASPT2, only: iALGO
    ! as in EQCTL2 (no direct case H, no F12, no SC-NEVPT2)
    if (IfChol .and. (iALGO == 1)) then
      if (RHSDIRECT) then
        call RHSOD_NOSYM(IVECW,IVECW)
      else
        call RHS_ZERO(IVECW)
        call RHSALL2(IVECW,IVECW)
      end if
    else
      call MKRHS(IVECW,IVECW)
    end if
  end subroutine Build_W

  subroutine Couplings(H)
    real(kind=wp), intent(out) :: H(nState)
    integer(kind=iwp) :: K
    do K=1,nState
      call MKTG3(CI_Lib_Space(1)%STSym,CI_Lib_Space(1)%STSym,CI(:,K),CI(:,JState),OVL,TG1,TG2,nTG3,TG3)
      call HCOUP(IVECW,IVECC,OVL,TG1,TG2,NA,TG3,nTG3,H(K))
    end do
  end subroutine Couplings

end subroutine TrDM_Pair

subroutine TrDM_Final(nSt,Ueff,Energy)

  integer(kind=iwp), intent(in) :: nSt
  real(kind=wp), intent(in) :: Ueff(nSt,nSt), Energy(nSt)
  integer(kind=iwp) :: I, iC, iOp, iSet, J, K, L, nPair
  real(kind=wp) :: EDiff, FLen, FVel, RMix, RVel, W
  real(kind=wp), allocatable :: M(:,:,:,:), MC(:,:,:,:), TstV(:,:)
  real(kind=wp), parameter :: AU2REDR = 200.0_wp*Debye, Two3rds = Two/Three
  character(len=*), parameter :: Title(2) = ['CASPT2, first-order wave functions           ', &
                                             'mixed: CASSCF (rotated) moments, CASPT2 dE   ']

  if (.not. allocated(P0)) return
  ! M(:,K,L,1) = <K|O|L> to first order, M(:,K,L,2) zeroth order only
  ! MC(:,K,L,iC): first-order contribution of case iC (A, C, D)
  call mma_allocate(M,nOp,nSt,nSt,2,Label='TrDM_M')
  call mma_allocate(MC,nOp,nSt,nSt,3,Label='TrDM_MC')
  M(:,:,:,:) = Zero
  MC(:,:,:,:) = Zero
  do L=1,nSt
    do K=1,nSt
      do J=1,nSt
        do I=1,nSt
          W = Ueff(I,K)*Ueff(J,L)
          M(:,K,L,2) = M(:,K,L,2)+W*P0(:,I,J)
          do iC=1,3
            MC(:,K,L,iC) = MC(:,K,L,iC)+W*(P1(:,I,J,iC)+P1T(:,J,I,iC))
          end do
        end do
      end do
    end do
  end do
  M(:,:,:,1) = M(:,:,:,2)+MC(:,:,:,1)+MC(:,:,:,2)+MC(:,:,:,3)
  ! f(len), R(vel), R(mix) of the first-order moments, for the test suite
  call mma_allocate(TstV,nTri_Elem(nSt-1),3,Label='TrDM_TstV')
  nPair = 0

  call TrDM_Write(nSt,Ueff,M)

  write(u6,*)
  write(u6,'(1x,a)') 'Transition moments between the CASPT2 states (keyword TRDM)'
  write(u6,'(1x,a)') '  PROP(J,I) = <J|O|I> = sum_pq O_pq <J|E_pq|I>, as in RASSI'
  write(u6,'(1x,a)') '  f in a.u., R as reduced rotatory strength [R] = 100 R/(D muB) (RASSI conventions);'
  write(u6,'(1x,a)') '  R in 10^-40 esu^2 cm^2 = 0.9274*[R]'
  do iSet=1,2
    write(u6,*)
    write(u6,'(1x,a)') trim(Title(iSet))
    write(u6,'(1x,a)') '   From   To     dE (eV)       f(len)       f(vel)       R(vel)       R(mix)'
    do I=1,nSt
      do J=1,nSt
        EDiff = Energy(J)-Energy(I)
        if (EDiff <= Zero) cycle
        FLen = Two3rds*EDiff*sum(M(1:3,J,I,iSet)**2)
        FVel = Two3rds*sum(M(4:6,J,I,iSet)**2)/EDiff
        RVel = -Half/EDiff*sum(M(4:6,J,I,iSet)*M(7:9,J,I,iSet))*AU2REDR
        RMix = -Half*sum(M(1:3,J,I,iSet)*M(7:9,J,I,iSet))*AU2REDR
        write(u6,'(1x,2i6,f12.4,4es13.4)') I,J,EDiff*auToeV,FLen,FVel,RVel,RMix
        if (iSet == 1) then
          nPair = nPair+1
          TstV(nPair,:) = [FLen,RVel,RMix]
        end if
      end do
    end do
    write(u6,*)
    write(u6,'(1x,a)') '   From   To   PROP(J,I): MLTPL 1 (x,y,z), VELOCITY (x,y,z), ANGMOM (x,y,z)'
    do I=1,nSt
      do J=I+1,nSt
        write(u6,'(1x,2i6,9es16.8)') I,J,(M(iOp,J,I,iSet),iOp=1,nOp)
      end do
    end do
  end do
  write(u6,*)
  write(u6,'(1x,a)') 'Analysis, PROP(J,I): zeroth order and the first-order terms of cases A (VJTU), C (ATVX), D (AIVX)'
  do I=1,nSt
    do J=I+1,nSt
      write(u6,'(1x,2i6,a,9es16.8)') I,J,' 0th',(M(iOp,J,I,2),iOp=1,nOp)
      write(u6,'(1x,12x,a,9es16.8)') '   A',(MC(iOp,J,I,1),iOp=1,nOp)
      write(u6,'(1x,12x,a,9es16.8)') '   C',(MC(iOp,J,I,2),iOp=1,nOp)
      write(u6,'(1x,12x,a,9es16.8)') '   D',(MC(iOp,J,I,3),iOp=1,nOp)
    end do
  end do
  write(u6,*)
  if (nPair > 0) then
    call Add_Info('TRDM_FLEN',TstV(:,1),nPair,6)
    call Add_Info('TRDM_RVEL',TstV(:,2),nPair,4)
    call Add_Info('TRDM_RMIX',TstV(:,3),nPair,4)
  end if

  call mma_deallocate(TstV)
  call mma_deallocate(M)
  call mma_deallocate(MC)
  call mma_deallocate(Oao)
  call mma_deallocate(P0)
  call mma_deallocate(P1)
  call mma_deallocate(P1T)
  call mma_deallocate(XAO)

end subroutine TrDM_Final

subroutine TrDM_Write(nSt,Ueff,M)

  integer(kind=iwp), intent(in) :: nSt
  real(kind=wp), intent(in) :: Ueff(nSt,nSt), M(nOp,nSt,nSt,2)
  integer(kind=iwp) :: iDisk, iHdr(2), iOp, J, K, L, Lu, nB
  real(kind=wp) :: Dev
  real(kind=wp), allocatable :: DD(:,:), W(:,:,:), W2(:,:,:)
  integer(kind=iwp), external :: isFreeUnit

  nB = size(XAO,1,kind=iwp)
  ! dD^KL = T^KL + (T^LK)^T, with T^KL = sum_IJ Ueff(I,K) Ueff(J,L) X^IJ, rotated in place (both indices)
  call mma_allocate(W,nB,nB,nSt,Label='TrDM_W')
  call mma_allocate(W2,nB,nB,nSt,Label='TrDM_W2')
  call mma_allocate(DD,nB,nB,Label='TrDM_DD')
  do J=1,nSt
    call dgemm_('N','N',nB*nB,nSt,nSt,One,XAO(:,:,:,J),nB*nB,Ueff,nSt,Zero,W,nB*nB)
    XAO(:,:,:,J) = W(:,:,:)
  end do
  do K=1,nSt
    ! XAO(:,:,K,:) is not contiguous: rotate through two contiguous buffers
    W(:,:,:) = XAO(:,:,K,:)
    call dgemm_('N','N',nB*nB,nSt,nSt,One,W,nB*nB,Ueff,nSt,Zero,W2,nB*nB)
    XAO(:,:,K,:) = W2(:,:,:)
  end do
  call mma_deallocate(W2)
  Lu = isFreeUnit(30)
  call DaName(Lu,'PT2TDM')
  iDisk = 0
  iHdr(1) = nSt
  iHdr(2) = nB
  call iDaFile(Lu,1,iHdr,2,iDisk)
  Dev = Zero
  do K=1,nSt
    do L=1,nSt
      DD(:,:) = XAO(:,:,K,L)+transpose(XAO(:,:,L,K))
      call dDaFile(Lu,1,DD,nB*nB,iDisk)
      ! consistency with the contracted moments
      do iOp=1,nOp
        if (OpOK(iOp)) Dev = max(Dev,abs(sum(Oao(:,:,iOp)*DD)-(M(iOp,K,L,1)-M(iOp,K,L,2))))
      end do
    end do
  end do
  call DaClos(Lu)
  write(u6,'(1x,a,es10.2)') 'TRDM: first-order transition densities written to PT2TDM; check against the moments:',Dev
  call mma_deallocate(W)
  call mma_deallocate(DD)

end subroutine TrDM_Write

end module PT2_TrDM
