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

! Tests of SGUGA groups of states in one graph (heads with different
! numbers of electrons and spins, added and freed one by one) and of the
! doublet operator a~_p|Psi> (SG_ap_Psi) against the determinant expansions
! of the CSFs; the determinant expansions of the open-shell couplings at
! M_S < S (sg_csfdet) against those at M_S = S through S+; the middle level
! of a large CAS graph (CSF_Graph), also from the walk counts in real numbers;
! the CI transformation (SG_TRACI) for diagonal orbital transformations, and
! its measure of cancellation.
module test_sguga_mod

use fruit, only: assert_equals, assert_true
use SGUGA, only: CIS, EXS, generate_detspin, generate_twos, SG_Check_ap_Psi, SG_CSF_StepVec, sg_csfdet, SG_Epq_Psi, SG_Free, &
                 SG_Free_Group, SG_Init, SG_Init_Group, SG_Init_Light, SG_TRACI, SG_Xpq_Psi, SGS
use CSF_Graph, only: CSFG_Free, CSFG_Graph, CSFG_Make, CSFG_Mid_Real, CSFG_Walks
use Symmetry_Info, only: Mul
use Molcas, only: MxLev, MxSym
use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Zero, One, Ten, Half
use Definitions, only: wp, iwp, u6

implicit none
private

public :: test_csfdet_ms, test_group_c1, test_group_sym, test_midlev_large, test_traci_cancel, test_traci_diag

! the states (electrons, multiplicity): (4,1), (3,2), (4,3), (3,4)
integer(kind=iwp), parameter :: nState = 4, StEl(nState) = [4,3,4,3], StSpin(nState) = [1,2,3,4]
! the group of the states, and the states with the full tables
integer(kind=iwp), parameter :: iGroup = 1
logical(kind=iwp), parameter :: Full(nState) = [.true.,.false.,.true.,.false.]

integer(kind=iwp) :: nLev_, nRas_(MxSym,1), nRasEl_(1), NSM_(MxLev), nSym_

contains

subroutine test_group_c1()
  call run_group(5,1,[1,1,1,1,1])
end subroutine test_group_c1

subroutine test_group_sym()
  call run_group(5,2,[1,2,1,2,1])
end subroutine test_group_sym

!> Add the four states to one group one by one, free the first and add it
!> again: the CSF order of every state stays the same during its lifetime
!> (the first state has the order of its graph alone), the CSF counts are
!> those of the graphs alone, and a~_p, E_pq are right after every rebuild.
subroutine run_group(nLev,nSym,ISm)
  integer(kind=iwp), intent(in) :: nLev, nSym, ISm(nLev)
  integer(kind=iwp) :: iS, nCSF(MxSym,nState), p
  logical(kind=iwp) :: Active(nState)
  integer(kind=iwp), allocatable :: Alone1(:), Ref(:,:)

  nLev_ = nLev
  nSym_ = nSym
  nRas_(:,:) = 0
  do p=1,nLev
    nRas_(ISm(p),1) = nRas_(ISm(p),1)+1
  end do
  nRasEl_(1) = 0
  NSM_(:) = 0
  NSM_(1:nLev) = ISm(:)

  ! each state alone: its CSF counts, and the CSF order of the first one
  nCSF(:,:) = 0
  do iS=1,nState
    call SG_Init_Light(1,nSym,StEl(iS),StSpin(iS),nRas_,nRasEl_,1,xNLEV=nLev,xNSM=NSM_)
    nCSF(1:nSym,iS) = CIS(1)%NCSF(1:nSym)
    if (iS == 1) call Step_Keys(1,Alone1)
    call SG_Free(1)
  end do

  call mma_allocate(Ref,size(Alone1)+sum(nCSF),nState,Label='Ref')
  Ref(:,:) = -1
  Active(:) = .false.
  ! add the states one by one
  do iS=1,nState
    call Add_State(iS,Ref,Active,nCSF)
    if (iS == 1) call assert_true(all(Ref(1:size(Alone1),1) == Alone1(:)),'the first state has the order of its graph alone')
  end do
  call Check_Ops(Active)
  ! free the first state, then add it again
  call SG_Free_Group(1)
  Active(1) = .false.
  call Check_Orders(Ref,Active)
  call Check_Ops(Active)
  call Add_State(1,Ref,Active,nCSF)
  call Check_Ops(Active)

  do iS=1,nState
    call SG_Free_Group(iS)
  end do
  call mma_deallocate(Ref)
  call mma_deallocate(Alone1)

end subroutine run_group

!> Add state iS to the group, check its CSF counts, record its CSF order and
!> check that those of the other states did not change.
subroutine Add_State(iS,Ref,Active,nCSF)
  integer(kind=iwp), intent(in) :: iS, nCSF(MxSym,nState)
  integer(kind=iwp), intent(inout) :: Ref(:,:)
  logical(kind=iwp), intent(inout) :: Active(nState)
  integer(kind=iwp), allocatable :: Keys(:)

  call SG_Init_Group(iS,iGroup,Full(iS),nSym_,StEl(iS),StSpin(iS),nRas_,nRasEl_,1,nLev_,NSM_)
  call assert_equals(nCSF(1:nSym_,iS),CIS(iS)%NCSF(1:nSym_),nSym_,'CSF counts of a state of the group')
  call Step_Keys(iS,Keys)
  Ref(:,iS) = -1
  Ref(1:size(Keys),iS) = Keys(:)
  call mma_deallocate(Keys)
  Active(iS) = .true.
  call Check_Orders(Ref,Active)
end subroutine Add_State

!> The CSF orders of the active states are those recorded when they were
!> added.
subroutine Check_Orders(Ref,Active)
  integer(kind=iwp), intent(in) :: Ref(:,:)
  logical(kind=iwp), intent(in) :: Active(nState)
  integer(kind=iwp) :: iS
  integer(kind=iwp), allocatable :: Keys(:)
  do iS=1,nState
    if (.not. Active(iS)) cycle
    call Step_Keys(iS,Keys)
    call assert_true(all(Ref(1:size(Keys),iS) == Keys(:)),'the CSF order of a state does not change')
    call mma_deallocate(Keys)
  end do
end subroutine Check_Orders

!> The step vectors of all CSFs of state iS (symmetry by symmetry), packed.
subroutine Step_Keys(iS,Keys)
  integer(kind=iwp), intent(in) :: iS
  integer(kind=iwp), allocatable, intent(out) :: Keys(:)
  integer(kind=iwp) :: I, ISY, k, n, Step(MxLev)
  call mma_allocate(Keys,sum(CIS(iS)%NCSF(1:nSym_)),Label='Keys')
  n = 0
  do ISY=1,nSym_
    do I=1,CIS(iS)%NCSF(ISY)
      call SG_CSF_StepVec(SGS(iS),CIS(iS),ISY,I,Step(1:nLev_))
      n = n+1
      Keys(n) = ISY
      do k=1,nLev_
        Keys(n) = 4*Keys(n)+Step(k)
      end do
    end do
  end do
end subroutine Step_Keys

!> a~_p and its adjoint between all active pairs (N, S) -> (N-1, S+-1/2),
!> and E_pq of the states with the full tables (split-graph tables against
!> the ASTA walk generation), for every level and symmetry.
subroutine Check_Ops(Active)
  logical(kind=iwp), intent(in) :: Active(nState)
  integer(kind=iwp) :: iB, iF, iK, ISY, ISYS, J, nNZ, nNZ_Tot, p, q
  real(kind=wp) :: dE, Dev, Dev_Max
  real(kind=wp), allocatable :: C(:), S1(:), S2(:)

  Dev_Max = Zero
  nNZ_Tot = 0
  do iK=1,nState
    do iB=1,nState
      if ((.not. Active(iK)) .or. (.not. Active(iB))) cycle
      if ((StEl(iB) /= StEl(iK)-1) .or. (abs(StSpin(iB)-StSpin(iK)) /= 1)) cycle
      do p=1,nLev_
        do ISY=1,nSym_
          ! a~_p: N (iK) -> N-1 (iB), and the adjoint
          call SG_Check_ap_Psi(iK,iB,p,ISY,.false.,1000,Dev,nNZ)
          Dev_Max = max(Dev_Max,Dev)
          nNZ_Tot = nNZ_Tot+nNZ
          call SG_Check_ap_Psi(iB,iK,p,ISY,.true.,1000,Dev,nNZ)
          Dev_Max = max(Dev_Max,Dev)
          nNZ_Tot = nNZ_Tot+nNZ
        end do
      end do
    end do
  end do
  call assert_true(Dev_Max < 1.0e-12_wp,'SG_ap_Psi agrees with the determinant expansions')
  call assert_true(nNZ_Tot > 0,'nonzero a~_p elements were tested')
  write(u6,'(a,i0,a,es9.2)') ' a~_p: ',nNZ_Tot,' nonzero elements, largest deviation ',Dev_Max

  do iF=1,nState
    if ((.not. Active(iF)) .or. (.not. Full(iF))) cycle
    dE = Zero
    do ISY=1,nSym_
      if (CIS(iF)%NCSF(ISY) == 0) cycle
      call mma_allocate(C,CIS(iF)%NCSF(ISY),Label='C')
      do J=1,size(C)
        C(J) = sin(real(7*J+3*ISY,kind=wp))
      end do
      do p=1,nLev_
        do q=1,nLev_
          ISYS = Mul(Mul(SGS(iF)%ISm(p),SGS(iF)%ISm(q)),ISY)
          if (CIS(iF)%NCSF(ISYS) == 0) cycle
          call mma_allocate(S1,CIS(iF)%NCSF(ISYS),Label='S1')
          call mma_allocate(S2,CIS(iF)%NCSF(ISYS),Label='S2')
          S1(:) = Zero
          call SG_Xpq_Psi(iF,p,q,One,ISY,C,S1,.false.)
          S2(:) = Zero
          call SG_Epq_Psi(SGS(iF),CIS(iF),EXS(iF),p,q,One,ISY,C,S2)
          dE = max(dE,maxval(abs(S1-S2)))
          call mma_deallocate(S1)
          call mma_deallocate(S2)
        end do
      end do
      call mma_deallocate(C)
    end do
    call assert_true(dE < 1.0e-12_wp,'E_pq from the tables of a state of the group')
    write(u6,'(a,i0,a,es9.2)') ' E_pq of state ',iF,' (full tables): largest deviation ',dE
  end do
end subroutine Check_Ops

!> The determinant expansions U(M) of the genealogical couplings of up to 7
!> open shells (sg_csfdet) for every 2M_S = 2S, 2S-2, ... >= 0: the columns
!> of U(M) are orthonormal, and S+ U(M) = sqrt((S-M)(S+M+1)) U(M+1) with
!> the same sign for all couplings (S+ = sum of the s+ of the open shells).
subroutine test_csfdet_ms()
  integer(kind=iwp), parameter :: MaxOpen = 7
  integer(kind=iwp) :: i, iDet, jDet, Map(0:2**MaxOpen-1), mult, ms2, nCase, nCSF, nDet, nDetU, nOpen
  real(kind=wp) :: Dev_Norm, Dev_SUp, Fac, M, S
  integer(kind=iwp), allocatable :: DetSpin(:,:), DetSpinU(:,:), Twos(:,:)
  real(kind=wp), allocatable :: Ovl(:,:), U(:,:), UU(:,:), W(:,:)
  Dev_Norm = Zero
  Dev_SUp = Zero
  nCase = 0
  do nOpen=1,MaxOpen
    do mult=1+mod(nOpen,2),nOpen+1,2
      call generate_twos(nOpen,mult,Twos,nCSF)
      S = Half*real(mult-1,kind=wp)
      do ms2=mult-1,mod(mult-1,2),-2
        call generate_detspin(nOpen,ms2,DetSpin,nDet)
        call mma_allocate(U,nDet,nCSF,Label='U')
        call sg_csfdet(nOpen,nDet,DetSpin,nCSF,Twos,U)
        call mma_allocate(Ovl,nCSF,nCSF,Label='Ovl')
        Ovl(:,:) = Ovl_TN(U,U,nDet,nCSF)
        do i=1,nCSF
          Ovl(i,i) = Ovl(i,i)-One
        end do
        Dev_Norm = max(Dev_Norm,maxval(abs(Ovl)))
        call mma_deallocate(Ovl)
        if (ms2 < mult-1) then
          ! S+ U(M) in the determinants of M+1
          call generate_detspin(nOpen,ms2+2,DetSpinU,nDetU)
          call mma_allocate(UU,nDetU,nCSF,Label='UU')
          call sg_csfdet(nOpen,nDetU,DetSpinU,nCSF,Twos,UU)
          Map(:) = 0
          do jDet=1,nDetU
            Map(Spin_Code(nOpen,DetSpinU(:,jDet))) = jDet
          end do
          call mma_allocate(W,nDetU,nCSF,Label='W')
          W(:,:) = Zero
          do iDet=1,nDet
            do i=1,nOpen
              if (DetSpin(i,iDet) /= 0) cycle
              jDet = Map(Spin_Code(nOpen,DetSpin(:,iDet))+2**(i-1))
              W(jDet,:) = W(jDet,:)+U(iDet,:)
            end do
          end do
          M = Half*real(ms2,kind=wp)
          Fac = sqrt((S-M)*(S+M+One))
          Dev_SUp = max(Dev_SUp,maxval(abs(W(:,:)-Fac*UU(:,:))))
          nCase = nCase+1
          call mma_deallocate(W)
          call mma_deallocate(UU)
          call mma_deallocate(DetSpinU)
        end if
        call mma_deallocate(U)
        call mma_deallocate(DetSpin)
      end do
      call mma_deallocate(Twos)
    end do
  end do
  write(u6,'(A,I0,2(A,ES9.2))') ' sg_csfdet: ',nCase,' (S, M) pairs, orthonormality ',Dev_Norm,', S+ relation ',Dev_SUp
  call assert_true(Dev_Norm < 1.0e-13_wp,'sg_csfdet: orthonormal couplings at every M_S')
  call assert_true(Dev_SUp < 1.0e-13_wp,'sg_csfdet: S+ U(M) = sqrt((S-M)(S+M+1)) U(M+1)')
  call assert_true(nCase > 0,'pairs of M_S were tested')
end subroutine test_csfdet_ms

!> the open-shell spins (1 = alpha) as a bit pattern, as in generate_detspin
function Spin_Code(nOpen,Spin)
  integer(kind=iwp) :: Spin_Code
  integer(kind=iwp), intent(in) :: nOpen, Spin(nOpen)
  integer(kind=iwp) :: i
  Spin_Code = 0
  do i=1,nOpen
    if (Spin(i) /= 0) Spin_Code = ibset(Spin_Code,i-1)
  end do
end function Spin_Code

! CAS(23,23) doublet without symmetry: the walk imbalance |RAW-DAW| exceeds
! 10**6 at every level, and the middle level must still be the level of the
! smallest imbalance (not level 1). The CSF count is the Weyl dimension
! 2/24*C(24,11)*C(24,13). The count in real numbers (CSFG_Mid_Real, used when
! the walk counts exceed the integer range) chooses the same level.
subroutine test_midlev_large()
  integer(kind=iwp) :: IL, IV, MidLev, MidRef, NW, NWMin
  type(CSFG_Graph) :: G
  type(CSFG_Walks) :: W
  integer(kind=iwp), parameter :: Mult = 2, nEl = 23, nOrb = 23
  call Make_CAS(G,W,nEl,nOrb,Mult)
  MidRef = 0
  NWMin = 0
  do IL=1,nOrb-1
    NW = 0
    do IV=G%LTV(IL),G%LTV(IL-1)-1
      NW = NW+abs(G%RAW(IV,4)-G%DAW(IV,4))
    end do
    if ((MidRef == 0) .or. (NW < NWMin)) then
      MidRef = IL
      NWMin = NW
    end if
  end do
  call assert_true(NWMin > 1000000,'the imbalance exceeds 10**6 at every level')
  call assert_equals(MidRef,G%MidLev,'the middle level is the level of the smallest imbalance')
  call assert_equals(519227905728_iwp,W%NCSF(1),'the CSF count of CAS(23,23), doublet')
  MidLev = G%MidLev
  call CSFG_Mid_Real(G)
  call assert_equals(MidLev,G%MidLev,'real counts: the middle level of CAS(23,23), doublet')
  call CSFG_Free(G,W)
  ! a quartet (5,7), whose middle level is not nLev/2
  call Make_CAS(G,W,5,7,4)
  MidLev = G%MidLev
  call CSFG_Mid_Real(G)
  call assert_equals(MidLev,G%MidLev,'real counts: the middle level of CAS(5,7), quartet')
  call CSFG_Free(G,W)
end subroutine test_midlev_large

!> The graph and walks of CAS(nEl,nOrb) without symmetry, multiplicity Mult.
subroutine Make_CAS(G,W,nEl,nOrb,Mult)
  type(CSFG_Graph), intent(inout) :: G
  type(CSFG_Walks), intent(inout) :: W
  integer(kind=iwp), intent(in) :: nEl, nOrb, Mult
  G%nSym = 1
  G%nActEl = nEl
  G%iSpin = Mult
  G%nLev = nOrb
  G%nRsPrt = 1
  G%nRas(:,:) = 0
  G%nRas(1,1) = nOrb
  G%nRasEl(:) = 0
  G%nRasEl(1) = nEl
  G%nRasMx(:) = -1
  G%IFRAS = 1
  call mma_allocate(G%ISm,nOrb,Label='G%ISm')
  G%ISm(:) = 1
  call CSFG_Make(G,W)
end subroutine Make_CAS

!> The cancellation measure of SG_TRACI (Cancel) for a CAS(4,4) singlet:
!> (1) a transformation that maps exp(-H) u back to u (H of a step with
!> couplings of 1e3, so that the terms of the step are ~1e6 times its
!> result): Cancel against the largest (||v0|| + ||out - v0||)/||out|| of the
!> single-orbital steps, recomputed here from the vectors of the steps done
!> one at a time (v0 = t_kk^n_k times the input of the step, the scaling
!> from the step vectors of the CSFs), and the error of the result against
!> its estimate epsilon(1.0) Cancel; (2) a step that cancels to a zero
!> vector (t_11 = 0 on a vector of CSFs with level 1 occupied: the expanded
!> step leaves rounding noise) gives Cancel >= 1/epsilon(1.0), all digits
!> lost.
subroutine test_traci_cancel()
  integer(kind=iwp), parameter :: nLev = 4, nOcc(0:3) = [0,1,1,2], nT = nLev**2
  integer(kind=iwp) :: I, k, nCSF, nRas(MxSym,1), nRasEl(1), NSM(MxLev), Step(MxLev)
  real(kind=wp) :: Cancel, Cancel_k, Kappa, KMax, T(nT), Tk(nT)
  integer(kind=iwp), allocatable :: Occ(:,:)
  real(kind=wp), allocatable :: CI(:), U(:), V(:), V0(:)
  real(kind=wp), parameter :: Big = 1.0e3_wp

  nRas(:,:) = 0
  nRas(1,1) = nLev
  nRasEl(1) = 0
  NSM(:) = 0
  NSM(1:nLev) = 1
  call SG_Init(1,1,4,1,nRas,nRasEl,1,xNLEV=nLev,xNSM=NSM)
  nCSF = CIS(1)%NCSF(1)
  call mma_allocate(CI,nCSF,Label='CI')
  call mma_allocate(V,nCSF,Label='V')
  call mma_allocate(V0,nCSF,Label='V0')
  call mma_allocate(U,nCSF,Label='U')
  call mma_allocate(Occ,nLev,nCSF,Label='Occ')
  do I=1,nCSF
    call SG_CSF_StepVec(SGS(1),CIS(1),1,I,Step(1:nLev))
    Occ(:,I) = nOcc(Step(1:nLev))
    U(I) = sin(real(3*I+1,kind=wp))
  end do

  ! (1) T: the unit matrix but column 1 = (1, Big, Big, 0); its step is
  ! exp(H), H = Big (E_21 + E_31). CI = exp(-H) u from the step with -Big.
  T(:) = Zero
  do I=1,nLev
    T(I+(I-1)*nLev) = One
  end do
  T(2:3) = -Big
  CI(:) = U(:)
  call SG_TRACI(1,1,T,nT,CI,nCSF)
  T(2:3) = Big
  V(:) = CI(:)
  call SG_TRACI(1,1,T,nT,V,nCSF,Cancel)
  KMax = One
  V(:) = CI(:)
  do k=1,nLev
    Tk(:) = Zero
    do I=1,nLev
      Tk(I+(I-1)*nLev) = One
    end do
    Tk((k-1)*nLev+1:k*nLev) = T((k-1)*nLev+1:k*nLev)
    do I=1,nCSF
      V0(I) = T(k+(k-1)*nLev)**Occ(k,I)*V(I)
    end do
    call SG_TRACI(1,1,Tk,nT,V,nCSF,Cancel_k)
    Kappa = (sqrt(sum(V0**2))+sqrt(sum((V-V0)**2)))/sqrt(sum(V**2))
    KMax = max(KMax,Kappa)
    write(u6,'(A,I2,2ES12.4)') ' SG_TRACI step, cancellation (test, SG_TRACI)',k,Kappa,Cancel_k
  end do
  write(u6,'(A,2ES12.4)') ' SG_TRACI cancellation (test, SG_TRACI)',KMax,Cancel
  call assert_true(KMax > Big,'SG_TRACI: the test transformation cancels')
  call assert_true(abs(Cancel/KMax-One) < 1.0e-12_wp,'SG_TRACI: the cancellation measure')
  ! the result is u, to within the error that Cancel estimates
  write(u6,'(A,2ES12.4)') ' SG_TRACI back to u: error, epsilon*Cancel',maxval(abs(V-U))/maxval(abs(U)),epsilon(One)*Cancel
  call assert_true(maxval(abs(V-U)) < Ten*epsilon(One)*Cancel*maxval(abs(U)),'SG_TRACI: the error estimate')

  ! (2) t_11 = 0, vector on the CSFs with level 1 occupied
  Tk(:) = Zero
  do I=1,nLev
    Tk(I+(I-1)*nLev) = One
  end do
  Tk(1) = Zero
  do I=1,nCSF
    V(I) = merge(CI(I),Zero,Occ(1,I) > 0)
  end do
  call SG_TRACI(1,1,Tk,nT,V,nCSF,Cancel)
  write(u6,'(A,2ES12.4)') ' SG_TRACI t_11 = 0: max|result|, cancellation',maxval(abs(V)),Cancel
  call assert_true(maxval(abs(V)) < 1.0e-12_wp,'SG_TRACI: t_11 = 0 removes level 1')
  call assert_true(Cancel >= One/epsilon(One),'SG_TRACI: a step that cancels to zero')

  call mma_deallocate(U)
  call mma_deallocate(Occ)
  call mma_deallocate(V0)
  call mma_deallocate(V)
  call mma_deallocate(CI)
  call SG_Free(1)

end subroutine test_traci_cancel

!> SG_TRACI for diagonal orbital transformations of a CAS(4,4) singlet: the
!> coefficient of CSF I is multiplied by the product of t_kk**n_k(I) over the
!> levels k, exactly. Diagonal elements far from 1 (1e-5, 1e5) test the
!> scaling of the single-orbital step (an expansion around t_kk = 1 cancels
!> there and loses digits), t_kk = 0 the step for a vanishing diagonal.
subroutine test_traci_diag()
  integer(kind=iwp), parameter :: nLev = 4
  integer(kind=iwp) :: iCase
  real(kind=wp) :: TDiag(nLev)

  do iCase=1,2
    if (iCase == 1) then
      TDiag(:) = [1.0e-5_wp,0.3_wp,1.0e5_wp,1.7_wp]
    else
      TDiag(:) = [0.6_wp,Zero,2.5_wp,1.0e-5_wp]
    end if
    call Check_TRACI_Diag(nLev,TDiag)
  end do

end subroutine test_traci_diag

!> SG_TRACI of the diagonal transformation TD on a singlet of 4 electrons in nLev orbitals against
!> the exact scaling of the CSF coefficients.
subroutine Check_TRACI_Diag(nLev,TD)
  integer(kind=iwp), intent(in) :: nLev
  real(kind=wp), intent(in) :: TD(nLev)
  integer(kind=iwp) :: I, k, nCSF, nRas(MxSym,1), nRasEl(1), NSM(MxLev), nT, Step(MxLev)
  real(kind=wp) :: Dev, Fac
  real(kind=wp), allocatable :: CI(:), Ref(:), T(:)
  integer(kind=iwp), parameter :: nOcc(0:3) = [0,1,1,2]

  nRas(:,:) = 0
  nRas(1,1) = nLev
  nRasEl(1) = 0
  NSM(:) = 0
  NSM(1:nLev) = 1
  call SG_Init(1,1,4,1,nRas,nRasEl,1,xNLEV=nLev,xNSM=NSM)
  nCSF = CIS(1)%NCSF(1)
  call mma_allocate(CI,nCSF,Label='CI')
  call mma_allocate(Ref,nCSF,Label='Ref')
  nT = nLev**2
  call mma_allocate(T,nT,Label='T')
  T(:) = Zero
  do k=1,nLev
    T(k+(k-1)*nLev) = TD(k)
  end do
  Dev = Zero
  do I=1,nCSF
    CI(I) = One+0.1_wp*real(I,kind=wp)
    call SG_CSF_StepVec(SGS(1),CIS(1),1,I,Step(1:nLev))
    Fac = One
    do k=1,nLev
      if (nOcc(Step(k)) > 0) Fac = Fac*TD(k)**nOcc(Step(k))
    end do
    Ref(I) = Fac*CI(I)
  end do
  call SG_TRACI(1,1,T,nT,CI,nCSF)
  do I=1,nCSF
    if (Ref(I) == Zero) then
      Dev = max(Dev,abs(CI(I)))
    else
      Dev = max(Dev,abs(CI(I)/Ref(I)-One))
    end if
  end do
  call assert_true(Dev < 1.0e-13_wp,'SG_TRACI of a diagonal transformation')
  if (Dev >= 1.0e-13_wp) write(u6,'(A,ES10.2)') 'SG_TRACI of a diagonal transformation, largest deviation',Dev
  call mma_deallocate(T)
  call mma_deallocate(Ref)
  call mma_deallocate(CI)
  call SG_Free(1)
end subroutine Check_TRACI_Diag

!> A^T B of A(n,m), B(n,m)
function Ovl_TN(A,B,n,m) result(C)
  integer(kind=iwp), intent(in) :: n, m
  real(kind=wp), intent(in) :: A(n,m), B(n,m)
  real(kind=wp) :: C(m,m)
  integer(kind=iwp) :: i, j
  do j=1,m
    do i=1,m
      C(i,j) = sum(A(:,i)*B(:,j))
    end do
  end do
end function Ovl_TN

end module test_sguga_mod

program test_sguga

use fruit, only: fruit_finalize, fruit_summary, get_failed_count, init_fruit, run_test_case
use Definitions, only: iwp

implicit none
integer(kind=iwp) :: n_failed

call init_fruit()
call inimem()
! with LINALG=Runtime the BLAS/LAPACK routines are bound here (start() does this in programs)
call Init_LinAlg()

call test_driver()

call fruit_summary()
call fruit_finalize()
call get_failed_count(n_failed)
if (n_failed /= 0) error stop

contains

subroutine test_driver()
  use test_sguga_mod, only: test_csfdet_ms, test_group_c1, test_group_sym, test_midlev_large, test_traci_cancel, test_traci_diag
  call run_test_case(test_csfdet_ms,'test_csfdet_ms')
  call run_test_case(test_group_c1,'test_group_c1')
  call run_test_case(test_group_sym,'test_group_sym')
  call run_test_case(test_midlev_large,'test_midlev_large')
  call run_test_case(test_traci_diag,'test_traci_diag')
  call run_test_case(test_traci_cancel,'test_traci_cancel')
end subroutine test_driver

end program test_sguga
