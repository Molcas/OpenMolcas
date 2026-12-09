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
!
! MP2-F12 for closed-shell RHF references, called from MBPT2 (GATEWAY
! keyword F12). Default (F12_Approx = 2): the closed-shell limit of
! SF-[2]_R12 with the full projector Q F Q and the exact Hylleraas B (no
! GBC/EBC; SF2R12_ClosedShell, F12_ExactB_DD), the coupling to the
! conventional doubles (Shiozaki-Werner, Mol. Phys. 111, 607 (2013)) and
! the CABS singles. The one-projector approximation B with GBC/EBC below is
! kept as a comparison (MOLCAS_F12_DUMP=1), A (F12A) and the PySCF form
! (F12P) as diagnostics. Common definitions, with fixed amplitudes:
!
!   * Slater-type geminal f12 = -(1/gamma) exp(-gamma r12) (STG-nG fit, default 10G)
!   * SP ansatz with fixed amplitudes (Ten-no):
!       t(m,i,n,j) = 3/8 d_mi d_nj + 1/8 d_mj d_ni  (i /= j),  1/2 (i = j)
!     array convention X(m,i,n,j) = <mn|X|ij> = (mi|X|nj)
!   * ansatz 3 projector with the CABS (RI = OBS + CABS):
!       V = Y - sum_pq R_mpnq g_ipjq - sum_lc (R_mlnc g_iljc + R_mcnl g_icjl)
!       X = Rbar - (same with R R)
!     Y: f12/r12, R: f12, Rbar: f12^2 (p,q: OBS MOs, l: occupied, c: CABS)
!   * approximation A (diagnostic only):  B = tau + 1/2 (e_m+e_n+e_i+e_j) X,
!     tau = <mn| |grad_1 f12|^2 |ij> (the X terms cancel exactly for FIX).
!     Without the projector in the kinetic term this grossly overestimates
!     B for a Slater-type geminal (positive F12 energies).
!   * approximation B (default) with GBC/EBC ([F,Q12] = 0), derived as
!       B = <kl|f Q (F1+F2) f|mn>,  (F1+F2) f|mn> = [T,f]|mn>
!           + (e_m+e_n) f|mn> - [K1+K2,f]|mn>
!     (local potentials commute with f12), Q = 1 - P with P the pairs
!     removed by the ansatz-3 projector, resolved in the RI (OBS+CABS):
!       B' = sym[ tau - <f [K1+K2,f]> - W ],
!       W  = sum_{PQ in P} <kl|f|PQ> ( sum_R F_PR <RQ|f|mn> + F_QR <PR|f|mn>
!            - (e_m+e_n) <PQ|f|mn> ),
!     F the full Fock matrix over the RI; the (e_m+e_n) X terms cancel
!     the -(e_k+e_l) X term of the functional exactly (FIX amplitudes).
!   * F12_Approx = 3: the B matrix in the form of PySCF's mp2f12_slow
!     (for comparison only; see B_Approx_PySCF).
!   * E_F12 = 4 V.t - 2 V.t~ + 2 (tB).t - (tB).t~ - 2 e_mn (tX).t + e_mn (tX).t~
!     (t~: exchanged amplitudes), as in PySCF's mp2f12_slow
!   * CABS singles: second-order singles in the space OBS virtuals + CABS
!     (semi-canonical), Fock matrix h + 2J - K over the union basis.
!
! Frozen orbitals are excluded from the pairs (i,j,m,n) but kept in the
! projector (l runs over all occupied orbitals).

module F12_MP2F12

use F12_Union, only: F12_Union_Free, F12_Union_Init, nIrr, nUT
use F12_CABS, only: CCABS, F12_CABS_Free, F12_DGEMM, F12_Syev, nCABST
use F12_SF2R12, only: F12_ExactB_DD, F12_Sandw, F12_SF2R12_Energy
use F12_MOs, only: CMOU, EOrb, F12_Get_MOs, F12_MOs_Free, iOccIdx, iSymO, iVirIdx, nActT, nOccT, nOrbT
use F12_Transform, only: F12_Block, F12_Make_I2, F12_Transform_Free, F12_Use_DF
use F12_Kernel_Data, only: Free_Geminal, Kernel_GG, Kernel_GG_R, Set_STG, Set_STG_GradSq, Set_STG_Squared, STG_nGauss
use BLAS_wrappers, only: dgemm_
use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Zero, One, Two, Three, Four, Eight, Half
use Definitions, only: wp, iwp, u6

implicit none
private

! F12_Approx: 1 A, 2 B (GBC/EBC), 3 B in the form of PySCF's mp2f12_slow;
! F12_DF_Mode: density fitting of the F12 integrals with the RI auxiliary
! basis of GATEWAY: -1 automatic (if an RI basis exists), 0 off (keyword F12Exact)
integer(kind=iwp) :: F12_Approx = 2, F12_DF_Mode = -1
! F12_Gamma: geminal exponent (keyword F12Gamma)
real(kind=wp) :: F12_Gamma = One
! Do_F12: MP2-F12 requested (GATEWAY keyword F12 or an MBPT2 F12 keyword)
logical(kind=iwp) :: Do_F12 = .false.

public :: Do_F12, F12_Approx, F12_DF_Mode, F12_Gamma, F12_MP2F12_Energy

contains

subroutine F12_MP2F12_Energy(nFro,EF12,ESingles,FockDev)

  use Basis_Info, only: nBas_ABS, nBas_Aux
  use F12_DF, only: F12_DF_Free
  use F12_OneEl_Mod, only: F12_Union_OneEl_CABS

# include "f12_geminal_blocks_interface.fh"

  ! nFro: frozen orbitals per irrep (excluded from the pairs); EF12: F12
  ! correction incl. the coupling; ESingles: CABS singles; FockDev: max
  ! deviation of the F12 Fock matrix from the SCF orbital energies (check)
  integer(kind=iwp), intent(in) :: nFro(0:7)
  real(kind=wp), intent(out) :: EF12, ESingles, FockDev
  integer(kind=iwp) :: i, ia, j, k, kk, l, m, n, nA, nDiff, nO, nOrb, nP, nV, nX
  real(kind=wp) :: E_B, E_Bx, E_C, E_D, E_V, E_X, LamMin, s1, s2, SigMax, SigMin, TCpu, TimM(0:6), Tmp, TWall
  logical(kind=iwp) :: Legacy
  character(len=8) :: DumpVal, EnvP
  character :: ApproxLabel
  integer(kind=iwp), allocatable :: iAct(:)
  real(kind=wp), allocatable :: BB(:,:,:,:), CO(:,:), CP(:,:), e(:), Eye(:,:), F(:,:), fBP(:,:), FJ(:,:), FK(:,:), FP(:,:), &
                                FPtmp(:,:), G_PP(:,:,:,:), hBP(:,:), kBP(:,:), R_PP(:,:,:,:), RB(:,:,:,:), RBP(:,:,:,:), SU(:,:), &
                                t(:,:,:,:), tau(:,:,:,:), Tmp4(:,:,:,:), TU(:,:), VU(:,:), VV(:,:,:,:), Wk(:,:,:,:), &
                                Wk_mn(:,:,:,:), XX(:,:,:,:), Y(:,:,:,:)
  logical(kind=iwp), allocatable :: lGen(:)

  TimM(:) = Zero
  call Tick(0)
  nDiff = 0
  call IniSew(.true.,nDiff)
  if (sum(nBas_ABS(0:nIrr-1)) == 0) then
    call WarningMessage(2,'MP2-F12: no auxiliary basis for the CABS; give F12 (or ABSB) in GATEWAY.')
    call Abend()
  end if
  call F12_Union_Init(.true.)
  F12_Use_DF = (F12_DF_Mode /= 0) .and. (sum(nBas_Aux(0:nIrr-1)) > 0)
  if (F12_Use_DF) then
    write(u6,'(6x,a)') 'MP2-F12: F12 integrals by robust density fitting with the RI auxiliary basis'
  else
    write(u6,'(6x,a)') 'MP2-F12: exact four-center F12 integrals'
  end if

  ! union one-electron integrals and the CABS
  call F12_Union_OneEl_CABS(SU,TU,VU,SigMin,SigMax,LamMin)
  nX = nCABST

  ! orbitals; active occupied = occupied minus the lowest nFro(irrep) per irrep
  call F12_Get_MOs()
  if (nActT > 0) then
    call WarningMessage(2,'MP2-F12: closed-shell (RHF) references only.')
    call Abend()
  end if
  nO = nOccT
  nOrb = nOrbT
  nV = nOrb-nO
  nP = nOrb+nX
  call mma_allocate(iAct,nO,label='iAct')
  nA = 0
  do i=1,nO
    k = count(iSymO(iOccIdx(1:i)) == iSymO(iOccIdx(i)),kind=iwp)   ! rank within its irrep
    if (k > nFro(iSymO(iOccIdx(i)))) then
      nA = nA+1
      iAct(nA) = i
    end if
  end do
  call mma_allocate(e,nOrb,label='e')
  e(:) = EOrb(:)
  call mma_allocate(CO,nUT,nO,label='CO')
  CO(:,:) = CMOU(:,iOccIdx(1:nO))
  ! P space: all OBS MOs (occupied first, then virtual) + CABS
  call mma_allocate(CP,nUT,nP,label='CP')
  CP(:,1:nO) = CO(:,:)
  CP(:,nO+1:nOrb) = CMOU(:,iVirIdx(1:nV))
  CP(:,nOrb+1:nP) = CCABS(:,1:nX)

  select case (F12_Approx)
    case (1)
      ApproxLabel = 'A'
    case (3)
      ApproxLabel = 'P'
    case default
      ApproxLabel = 'B'
  end select
  write(u6,'(/,6x,a)') 'MP2-F12/3'//ApproxLabel//'(FIX) with a Slater-type geminal'
  write(u6,'(6x,a,f8.4)') '  geminal exponent gamma          :',F12_Gamma
  write(u6,'(6x,a,i0,a)') '  Slater geminal fit              : STG-',STG_nGauss,'G'
  write(u6,'(6x,a,4i6)') '  occupied, active, virtual, CABS :',nO,nA,nV,nX
  write(u6,'(6x,a,es10.2)') '  smallest OBS+ABS overlap eigenv.:',LamMin

  call Tick(1)
  ! --- Coulomb pass: g blocks, J and K
  call mma_allocate(FJ,nUT,nUT,label='FJ')
  call mma_allocate(FK,nUT,nUT,label='FK')
  call F12_Make_I2(.false.,CO,nO,FJ,FK)
  call mma_allocate(G_PP,nO,nP,nO,nP,label='G_PP')
  call F12_Block(CP,nP,CP,nP,G_PP)
  ! union Fock matrix h + 2J - K, in the P space
  call mma_allocate(F,nUT,nUT,label='F')
  F(:,:) = TU(:,:)+VU(:,:)+Two*FJ(:,:)-FK(:,:)
  call mma_allocate(FP,nP,nP,label='FP')
  call mma_allocate(FPtmp,nP,nP,label='FPtmp')
  call F12_Sandw(F,CP,nP,FP)
  FockDev = Zero
  do k=1,nOrb
    do l=1,nOrb
      if (k == l) then
        FockDev = max(FockDev,abs(FP(k,k)-e(Map_P(k))))
      else
        FockDev = max(FockDev,abs(FP(k,l)))
      end if
    end do
  end do
  write(u6,'(6x,a,es10.2)') '  OBS Fock matrix vs SCF orbital energies, max dev:',FockDev

  ! the one-projector intermediates are only needed for the diagnostic
  ! approximations (A, P) or a dump; approximation B uses F12_SF2R12
  call get_environment_variable('MOLCAS_F12_DUMP',DumpVal)
  Legacy = (F12_Approx /= 2) .or. (DumpVal(1:1) == '1')
  call mma_allocate(R_PP,nO,nP,nO,nP,label='R_PP')
  call mma_allocate(Y,nO,nO,nO,nO,label='Y')
  call mma_allocate(RBP,nO,nO,nO,nP,label='RBP')    ! (mi|f12^2|nP)
  call mma_allocate(tau,nO,nO,nO,nO,label='tau')
  if (.not. Legacy) then
    ! geminal passes over the generating (active) occupied orbitals only
    call mma_allocate(lGen,nO,label='lGen')
    call mma_allocate(Eye,nO,nO,label='Eye')
    lGen(:) = .false.
    lGen(iAct(1:nA)) = .true.
    Eye(:,:) = Zero
    do i=1,nO
      Eye(i,i) = One
    end do
    call F12_Geminal_Blocks(F12_Gamma,nO,CO,lGen,Eye,nP,CP,Y,RBP,tau,R=R_PP)
    call mma_deallocate(lGen)
    call mma_deallocate(Eye)
  else
    ! --- f12 pass
    call Set_STG(F12_Gamma,Kernel_GG)
    call F12_Make_I2(.true.,CO,nO)
    call F12_Block(CP,nP,CP,nP,R_PP)
    ! --- f12/r12
    call Set_STG(F12_Gamma,Kernel_GG_R)
    call F12_Make_I2(.true.,CO,nO,OBSOnly=.true.)
    call F12_Block(CO,nO,CO,nO,Y)
    ! --- f12^2
    call Set_STG_Squared(F12_Gamma)
    call F12_Make_I2(.true.,CO,nO)
    call F12_Block(CO,nO,CP,nP,RBP)
    ! --- |grad_1 f12|^2
    call Set_STG_GradSq(F12_Gamma)
    call F12_Make_I2(.true.,CO,nO,OBSOnly=.true.)
    call F12_Block(CO,nO,CO,nO,tau)
    call Free_Geminal()
  end if
  call mma_allocate(RB,nO,nO,nO,nO,label='RB')
  RB(:,:,:,:) = RBP(:,:,:,1:nO)
  call F12_Transform_Free()
  call Tick(2)

  ! --- intermediates V and X (all occupied indices; P index ranges:
  !     1:nO occupied, 1:nOrb OBS, nOrb+1:nP CABS)
  call mma_allocate(VV,nO,nO,nO,nO,label='VV')
  call mma_allocate(XX,nO,nO,nO,nO,label='XX')
  VV(:,:,:,:) = Y(:,:,:,:)
  XX(:,:,:,:) = RB(:,:,:,:)
  if (Legacy) then
    do j=1,nO
      do n=1,nO
        do i=1,nO
          do m=1,nO
            s1 = Zero
            s2 = Zero
            ! sum_pq over OBS
            do kk=1,nOrb
              do k=1,nOrb
                s1 = s1+R_PP(m,k,n,kk)*G_PP(i,k,j,kk)
                s2 = s2+R_PP(m,k,n,kk)*R_PP(i,k,j,kk)
              end do
            end do
            ! sum over occupied l and CABS c, both orders
            do kk=nOrb+1,nP
              do l=1,nO
                s1 = s1+R_PP(m,l,n,kk)*G_PP(i,l,j,kk)+R_PP(m,kk,n,l)*G_PP(i,kk,j,l)
                s2 = s2+R_PP(m,l,n,kk)*R_PP(i,l,j,kk)+R_PP(m,kk,n,l)*R_PP(i,kk,j,l)
              end do
            end do
            VV(m,i,n,j) = VV(m,i,n,j)-s1
            XX(m,i,n,j) = XX(m,i,n,j)-s2
          end do
        end do
      end do
    end do
  end if

  call mma_allocate(BB,nO,nO,nO,nO,label='BB')
  call mma_allocate(Wk_mn,nO,nO,nO,nO,label='Wk_mn')
  if (F12_Approx == 1) then
    ! --- approximation A: B = tau + 1/2 (e_m+e_n+e_i+e_j) X
    do j=1,nO
      do n=1,nO
        do i=1,nO
          do m=1,nO
            BB(m,i,n,j) = tau(m,i,n,j)+Half*(eo(m)+eo(n)+eo(i)+eo(j))*XX(m,i,n,j)
          end do
        end do
      end do
    end do
  else if (F12_Approx == 3) then
    call B_Approx_PySCF()
  else if (Legacy) then
    call B_Approx_GBC()
  else
    BB(:,:,:,:) = Zero
  end if

  ! optional dump of all intermediates for external checks (MOLCAS_F12_DUMP=1)
  call Dump_Intermediates()

  ! --- fixed amplitudes over the active pairs, energy
  call mma_allocate(t,nO,nO,nO,nO,label='t')
  t(:,:,:,:) = Zero
  do ia=1,nA
    i = iAct(ia)
    do k=1,nA
      j = iAct(k)
      if (i == j) then
        t(i,i,i,i) = Half
      else
        t(i,i,j,j) = Three/Eight
        t(i,j,j,i) = One/Eight
      end if
    end do
  end do
  E_V = Zero
  do j=1,nO
    do n=1,nO
      do i=1,nO
        do m=1,nO
          E_V = E_V+Four*VV(m,i,n,j)*t(m,i,n,j)-Two*VV(m,i,n,j)*t(n,i,m,j)
        end do
      end do
    end do
  end do
  call mma_allocate(Wk,nO,nO,nO,nO,label='Wk')
  call tContract(BB,Wk)
  E_B = Zero
  do j=1,nO
    do n=1,nO
      do i=1,nO
        do m=1,nO
          E_B = E_B+Two*Wk(m,i,n,j)*t(m,i,n,j)-Wk(m,i,n,j)*t(n,i,m,j)
        end do
      end do
    end do
  end do
  call tContract(XX,Wk)
  E_X = Zero
  if (F12_Approx /= 2) then
    do j=1,nO
      do n=1,nO
        do i=1,nO
          do m=1,nO
            E_X = E_X-(eo(m)+eo(n))*(Two*Wk(m,i,n,j)*t(m,i,n,j)-Wk(m,i,n,j)*t(n,i,m,j))
          end do
        end do
      end do
    end do
  end if
  EF12 = E_V+E_B+E_X
  if (F12_Approx == 2) then
    ! approximation B with the full projector (Q F Q): the closed-shell
    ! limit of SF-[2]_R12 (F12_SF2R12); the one-projector B above (exact
    ! only if F(OBS,CABS) = 0) is printed for comparison
    if (Legacy) write(u6,'(6x,a,f20.12)') '  (one-projector B, EBC: E(F12)   :',EF12
    call SF2R12_ClosedShell(E_V,E_B,E_X,E_D,E_Bx)
    write(u6,'(6x,a,4f16.10)') '  SF-[2]R12 terms V, B0, X, Delta :',E_V,E_B,E_X,E_D
    ! exact Hylleraas F12-F12 term (no GBC); MOLCAS_F12_PUBLISHED=1: B0+X+Delta
    write(u6,'(6x,a,2f16.10)') '  B exact, B0+X+Delta             :',E_Bx,E_B+E_X+E_D
    call get_environment_variable('MOLCAS_F12_PUBLISHED',EnvP)
    if (EnvP(1:1) /= '1') then
      E_B = E_Bx
      E_X = Zero
      E_D = Zero
    end if
    ! coupling of the conventional doubles with the geminals through the
    ! Fock operator (OBS virtual - CABS): MP2 with dressed integrals
    call Tick(0)
    E_C = Coupling_Dressed()
    call Tick(5)
    write(u6,'(6x,a,f20.12)') '  coupling with conventional doubles:',E_C
    EF12 = E_V+E_B+E_X+E_D+E_C
  end if
  write(u6,'(6x,a,f20.12)') '  F12 energy, V term              :',E_V
  write(u6,'(6x,a,f20.12)') '  F12 energy, B term              :',E_B
  write(u6,'(6x,a,f20.12)') '  F12 energy, X term              :',E_X
  write(u6,'(6x,a,f20.12)') '  MP2-F12 correction E(F12)       :',EF12

  ! --- CABS singles: occupied block vs. complementary space (OBS virtuals + CABS)
  call Tick(0)
  ESingles = CABS_Singles()
  call Tick(6)
  write(u6,'(6x,a,6f9.2)') 'F12 MP2 wall times (s): setup, passes, SF, exact B, coupling, singles:',TimM(1:6)
  write(u6,'(6x,a,f20.12)') '  CABS singles correction         :',ESingles

  call mma_deallocate(RBP)
  call mma_deallocate(Wk_mn)
  call mma_deallocate(Wk)
  call mma_deallocate(t)
  call mma_deallocate(BB)
  call mma_deallocate(VV)
  call mma_deallocate(XX)
  call mma_deallocate(tau)
  call mma_deallocate(RB)
  call mma_deallocate(Y)
  call mma_deallocate(R_PP)
  call mma_deallocate(G_PP)
  call mma_deallocate(FP)
  call mma_deallocate(FPtmp)
  call mma_deallocate(F)
  call mma_deallocate(FJ)
  call mma_deallocate(FK)
  call mma_deallocate(CP)
  call mma_deallocate(CO)
  call mma_deallocate(e)
  call mma_deallocate(iAct)
  call mma_deallocate(SU)
  call mma_deallocate(TU)
  call mma_deallocate(VU)
  call F12_MOs_Free()
  call F12_CABS_Free()
  call F12_DF_Free()
  call F12_Union_Free()
  F12_Use_DF = .false.
  call ClsSew()

  contains

  ! Approximation B (PySCF mp2f12_slow), R(a,P,b,Q) = (aP|f12|bQ) with P
  ! ordered occupied / virtual / CABS; hBP = V+2J, kBP = K, fBP = hBP-kBP
  ! (no kinetic energy: it enters through tau)
  subroutine B_Approx_PySCF()
    integer(kind=iwp) :: i1, iQ, j1, k1, m1, n1
    real(kind=wp), allocatable :: Tm(:,:)
    call mma_allocate(hBP,nP,nP,label='hBP')
    call mma_allocate(kBP,nP,nP,label='kBP')
    call mma_allocate(fBP,nP,nP,label='fBP')
    call mma_allocate(Tm,nUT,nUT,label='Tm')
    Tm(:,:) = VU(:,:)+Two*FJ(:,:)
    call F12_Sandw(Tm,CP,nP,hBP)
    call F12_Sandw(FK,CP,nP,kBP)
    call mma_deallocate(Tm)
    fBP(:,:) = hBP(:,:)-kBP(:,:)
    call mma_allocate(Tmp4,nO,nP,nO,nP,label='Tmp4')
    BB(:,:,:,:) = Zero
    ! B1: tmp(m,i,n,j) = sum_P (mi|f^2|Pj) h(n,P);  B = 1/2 (tmp(m,i,n,j) + tmp(i,m,j,n))
    do j1=1,nO
      do n1=1,nO
        do i1=1,nO
          do m1=1,nO
            Wk_mn(m1,i1,n1,j1) = sum(RBP(m1,i1,j1,:)*hBP(n1,:))
          end do
        end do
      end do
    end do
    call Add_Swap(Half,Wk_mn,.false.,BB)
    ! B2: - sum_RQ [sum_P R(m,P,n,Q) k(P,R)] R(i,R,j,Q)
    call Half_Tr(kBP,1,nP,1,nP,1,nP,Tmp4)
    call Acc_RR(-One,Tmp4,1,nP,1,nP,BB)
    ! B3: - sum_{Q,k} [sum_P R(m,P,n,k) f(P,Q)] R(i,Q,k,j)
    call Half_Tr(fBP,1,nP,1,nP,1,nO,Tmp4)
    do j1=1,nO
      do n1=1,nO
        do i1=1,nO
          do m1=1,nO
            Tmp = Zero
            do k1=1,nO
              Tmp = Tmp+sum(Tmp4(m1,:,n1,k1)*R_PP(i1,:,k1,j1))
            end do
            BB(m1,i1,n1,j1) = BB(m1,i1,n1,j1)-Tmp
          end do
        end do
      end do
    end do
    ! B4: + sum_{l,c} [sum_k R(m,k,n,c) f(k,l)] R(l,i,j,c)
    call Half_Tr(fBP,1,nO,1,nO,nOrb+1,nP,Tmp4)
    do j1=1,nO
      do n1=1,nO
        do i1=1,nO
          do m1=1,nO
            Tmp = Zero
            do iQ=nOrb+1,nP
              Tmp = Tmp+sum(Tmp4(m1,1:nO,n1,iQ)*R_PP(1:nO,i1,j1,iQ))
            end do
            BB(m1,i1,n1,j1) = BB(m1,i1,n1,j1)+Tmp
          end do
        end do
      end do
    end do
    ! B5: - sum_{q,a} [sum_p R(m,p,n,a) f(p,q)] R(i,q,j,a)   (p,q OBS, a virtual)
    call Half_Tr(fBP,1,nOrb,1,nOrb,nO+1,nOrb,Tmp4)
    call Acc_RR(-One,Tmp4,1,nOrb,nO+1,nOrb,BB)
    ! B6: tmp1 = sum_{P,c} [sum_k R(m,k,n,c) f(k,P)] R(i,P,j,c)
    !          + sum_{p,b} [sum_c R(m,c,n,b) f(c,p)] R(i,p,j,b);  B -= tmp1 + tmp1(i,m,j,n)
    call Half_Tr(fBP,1,nO,1,nP,nOrb+1,nP,Tmp4)
    Wk_mn(:,:,:,:) = Zero
    call Acc_RR(One,Tmp4,1,nP,nOrb+1,nP,Wk_mn)
    call Half_Tr(fBP,nOrb+1,nP,1,nOrb,nO+1,nOrb,Tmp4)
    call Acc_RR(One,Tmp4,1,nOrb,nO+1,nOrb,Wk_mn)
    call Add_Swap(-One,Wk_mn,.false.,BB)
    ! symmetrize over the pair exchange (bra <-> ket) and add tau
    Wk_mn(:,:,:,:) = BB(:,:,:,:)
    BB(:,:,:,:) = tau(:,:,:,:)
    call Add_Swap(One,Wk_mn,.true.,BB)
    call mma_deallocate(Tmp4)
    call mma_deallocate(hBP)
    call mma_deallocate(kBP)
    call mma_deallocate(fBP)
  end subroutine B_Approx_PySCF

  ! Approximation B with GBC/EBC (see the module header). Here the X part
  ! is not included in B (it cancels for FIX); E_X is then zero.
  subroutine B_Approx_GBC()
    integer(kind=iwp) :: i1, j1, m1, n1, p1, q1
    logical(kind=iwp) :: NA
    real(kind=wp), allocatable :: FR(:,:,:,:)
    call mma_allocate(kBP,nP,nP,label='kBP')
    call F12_Sandw(FK,CP,nP,kBP)
    call mma_allocate(Tmp4,nO,nP,nO,nP,label='Tmp4')
    ! <mn|f K1 f|ij> = sum_PQR R(m,P,n,Q) K(P,R) R(i,R,j,Q)
    call Half_Tr(kBP,1,nP,1,nP,1,nP,Tmp4)
    Wk_mn(:,:,:,:) = Zero
    call Acc_RR(One,Tmp4,1,nP,1,nP,Wk_mn)
    ! <mn|f[K1+K2,f]|ij> = KK1(m,i,n,j) + KK1(n,j,m,i) - sum_P [ (mP|f2|nj) K(P,i) + (nP|f2|mi) K(P,j) ]
    do j1=1,nO
      do n1=1,nO
        do i1=1,nO
          do m1=1,nO
            BB(m1,i1,n1,j1) = tau(m1,i1,n1,j1)-Wk_mn(m1,i1,n1,j1)-Wk_mn(n1,j1,m1,i1) &
                              +sum(RBP(n1,j1,m1,:)*kBP(:,i1))+sum(RBP(m1,i1,n1,:)*kBP(:,j1))
          end do
        end do
      end do
    end do
    ! W: FR(i,P,j,Q) = sum_R F_PR R(i,R,j,Q) + F_QR R(i,P,j,R) - (e_i+e_j) R(i,P,j,Q)
    call mma_allocate(FR,nO,nP,nO,nP,label='FR')
    do q1=1,nP
      do j1=1,nO
        do i1=1,nO
          do p1=1,nP
            FR(i1,p1,j1,q1) = sum(FP(p1,:)*R_PP(i1,:,j1,q1))+sum(FP(q1,:)*R_PP(i1,p1,j1,:))-(eo(i1)+eo(j1))*R_PP(i1,p1,j1,q1)
          end do
        end do
      end do
    end do
    do j1=1,nO
      do n1=1,nO
        do i1=1,nO
          do m1=1,nO
            Tmp = Zero
            do q1=1,nP
              do p1=1,nP
                ! pairs removed by the ansatz-3 projector: an occupied index, or both OBS virtual
                NA = (p1 <= nO) .or. (q1 <= nO) .or. ((p1 <= nOrb) .and. (q1 <= nOrb))
                if (NA) Tmp = Tmp+R_PP(m1,p1,n1,q1)*FR(i1,p1,j1,q1)
              end do
            end do
            BB(m1,i1,n1,j1) = BB(m1,i1,n1,j1)-Tmp
          end do
        end do
      end do
    end do
    call mma_deallocate(FR)
    ! Hermitian part: B(m,i,n,j) = <mn|B|ij> -> 1/2 (B(m,i,n,j) + B(i,m,j,n))
    Wk_mn(:,:,:,:) = BB(:,:,:,:)
    BB(:,:,:,:) = Zero
    call Add_Swap(Half,Wk_mn,.false.,BB)
    call mma_deallocate(Tmp4)
    call mma_deallocate(kBP)
  end subroutine B_Approx_GBC

  ! half transformation of R_PP (index 2) for the B approximations:
  ! T(m,r,n,q) = sum_{p=p0..p1} R_PP(m,p,n,q) M(p,r), r = r0..r1, q = q0..q1
  ! (other elements of T untouched)
  subroutine Half_Tr(M,p0,p1,r0,r1,q0,q1,T)
    real(kind=wp), intent(in) :: M(nP,nP)
    integer(kind=iwp), intent(in) :: p0, p1, r0, r1, q0, q1
    real(kind=wp), intent(inout) :: T(nO,nP,nO,nP)
    integer(kind=iwp) :: n_, q_
    if ((p1 < p0) .or. (r1 < r0)) return
    do q_=q0,q1
      do n_=1,nO
        call dgemm_('N','N',nO,r1-r0+1,p1-p0+1,One,R_PP(1,p0,n_,q_),nO,M(p0,r0),nP,Zero,T(1,r0,n_,q_),nO)
      end do
    end do
  end subroutine Half_Tr

  ! A(m,i,n,j) += fac sum_{r=r0..r1, q=q0..q1} T(m,r,n,q) R_PP(i,r,j,q)
  subroutine Acc_RR(fac,T,r0,r1,q0,q1,A)
    real(kind=wp), intent(in) :: fac, T(nO,nP,nO,nP)
    integer(kind=iwp), intent(in) :: r0, r1, q0, q1
    real(kind=wp), intent(inout) :: A(nO,nO,nO,nO)
    integer(kind=iwp) :: i1, j1, m1, n1, qq
    real(kind=wp) :: Sm
    do j1=1,nO
      do n1=1,nO
        do i1=1,nO
          do m1=1,nO
            Sm = Zero
            do qq=q0,q1
              Sm = Sm+sum(T(m1,r0:r1,n1,qq)*R_PP(i1,r0:r1,j1,qq))
            end do
            A(m1,i1,n1,j1) = A(m1,i1,n1,j1)+fac*Sm
          end do
        end do
      end do
    end do
  end subroutine Acc_RR

  ! A += fac (W + W'), W'(m,i,n,j) = W(n,j,m,i) (Pair: bra <-> ket) or
  ! W(i,m,j,n) (.not. Pair: the Hermitian partner)
  subroutine Add_Swap(fac,W,Pair,A)
    real(kind=wp), intent(in) :: fac, W(nO,nO,nO,nO)
    logical(kind=iwp), intent(in) :: Pair
    real(kind=wp), intent(inout) :: A(nO,nO,nO,nO)
    integer(kind=iwp) :: i1, j1, m1, n1
    do j1=1,nO
      do n1=1,nO
        do i1=1,nO
          do m1=1,nO
            if (Pair) then
              A(m1,i1,n1,j1) = A(m1,i1,n1,j1)+fac*(W(m1,i1,n1,j1)+W(n1,j1,m1,i1))
            else
              A(m1,i1,n1,j1) = A(m1,i1,n1,j1)+fac*(W(m1,i1,n1,j1)+W(i1,m1,j1,n1))
            end if
          end do
        end do
      end do
    end do
  end subroutine Add_Swap

  ! MOLCAS_F12_DUMP=1: all intermediates to F12DUMP.dat (external checks)
  subroutine Dump_Intermediates()
    integer(kind=iwp) :: Ld, nv_
    character(len=8) :: Val
    integer(kind=iwp), external :: IsFreeUnit
    call get_environment_variable('MOLCAS_F12_DUMP',Val)
    if (Val(1:1) /= '1') return
    Ld = IsFreeUnit(43)
    call Molcas_Open(Ld,'F12DUMP.dat')
    write(Ld,'(6i8)') nO,nOrb,nX,nP,nA,F12_Approx
    write(Ld,'(4es26.17)') F12_Gamma
    write(Ld,'(4es26.17)') (eo(nv_),nv_=1,nO)
    write(Ld,'(4i8)') iAct(1:nA)
    write(Ld,'(4es26.17)') R_PP
    write(Ld,'(4es26.17)') G_PP
    write(Ld,'(4es26.17)') Y
    write(Ld,'(4es26.17)') RBP
    write(Ld,'(4es26.17)') tau
    write(Ld,'(4es26.17)') FP
    call mma_allocate(Wk,nUT,nUT,1,1,label='WkD')
    Wk(:,:,1,1) = VU(:,:)+Two*FJ(:,:)
    call F12_Sandw(Wk(:,:,1,1),CP,nP,FPtmp)
    write(Ld,'(4es26.17)') FPtmp
    call F12_Sandw(FK,CP,nP,FPtmp)
    write(Ld,'(4es26.17)') FPtmp
    call mma_deallocate(Wk)
    write(Ld,'(4es26.17)') VV
    write(Ld,'(4es26.17)') XX
    write(Ld,'(4es26.17)') BB
    close(Ld)
  end subroutine Dump_Intermediates

  ! orbital energy of occupied index m (position in CO)
  function eo(mo)
    real(kind=wp) :: eo
    integer(kind=iwp), intent(in) :: mo
    eo = e(iOccIdx(mo))
  end function eo

  ! index into EOrb of P-space orbital k (k <= nOrb)
  function Map_P(kp)
    integer(kind=iwp) :: Map_P
    integer(kind=iwp), intent(in) :: kp
    if (kp <= nO) then
      Map_P = iOccIdx(kp)
    else
      Map_P = iVirIdx(kp-nO)
    end if
  end function Map_P

  ! W(m,i,n,j) = sum_kl t(m,k,n,l) A(k,i,l,j)
  subroutine tContract(A,W)
    real(kind=wp), intent(in) :: A(nO,nO,nO,nO)
    real(kind=wp), intent(out) :: W(nO,nO,nO,nO)
    integer(kind=iwp) :: i1, j1, k1, l1, m1, n1
    W(:,:,:,:) = Zero
    do j1=1,nO
      do n1=1,nO
        do i1=1,nO
          do m1=1,nO
            Tmp = Zero
            do l1=1,nO
              do k1=1,nO
                Tmp = Tmp+t(m1,k1,n1,l1)*A(k1,i1,l1,j1)
              end do
            end do
            W(m1,i1,n1,j1) = Tmp
          end do
        end do
      end do
    end do
  end subroutine tContract

  ! B = C^T A C
  ! Coupled MP2-F12 (single-reference limit of CASPT2-F12, Shiozaki-Werner):
  ! the conventional amplitude equations contain
  !   C^{ij}_{ab} = sum_x [ f_ax Fg^{ij}_{xb} + Fg^{ij}_{ax} f_xb ],
  !   Fg^{ij}_{mu nu} = sum_kl <mu nu|f12|kl> t^{kl}_{ij} (SP: 3/8, 1/8),
  ! i.e. (ia|jb) -> (ia|jb) + C(i,a,j,b); the energy change is
  ! E2[(ia|jb)+C] - E2[(ia|jb)] (canonical orbitals, active pairs).
  ! Verified against a two-electron brute force (sf2r12_bruteforce.py).
  function Coupling_Dressed() result(EC)
    real(kind=wp) :: EC
    integer(kind=iwp) :: a_, b_, i_, ii, j_, jj, nVi, nXi
    real(kind=wp) :: Den, V0, V0x, Vp, Vpx
    real(kind=wp), allocatable :: Cd(:,:,:,:), FgVX(:,:), FgXV(:,:), Fvx(:,:), Wt(:,:)
    nVi = nOrb-nO
    nXi = nP-nOrb
    EC = Zero
    if ((nVi == 0) .or. (nXi == 0)) return
    call mma_allocate(Fvx,nVi,nXi,label='Fvx')
    call mma_allocate(FgVX,nVi,nXi,label='FgVX')
    call mma_allocate(FgXV,nXi,nVi,label='FgXV')
    call mma_allocate(Wt,nVi,nVi,label='Wt')
    call mma_allocate(Cd,nVi,nVi,nA,nA,label='Cd')
    Fvx(:,:) = FP(nO+1:nOrb,nOrb+1:nP)
    do jj=1,nA
      j_ = iAct(jj)
      do ii=1,nA
        i_ = iAct(ii)
        FgVX(:,:) = Three/Eight*R_PP(i_,nO+1:nOrb,j_,nOrb+1:nP)+One/Eight*R_PP(j_,nO+1:nOrb,i_,nOrb+1:nP)
        FgXV(:,:) = Three/Eight*R_PP(i_,nOrb+1:nP,j_,nO+1:nOrb)+One/Eight*R_PP(j_,nOrb+1:nP,i_,nO+1:nOrb)
        call F12_DGEMM('N','N',Fvx,FgXV,Wt)
        call F12_DGEMM('N','T',FgVX,Fvx,Wt,.true.)
        Cd(:,:,ii,jj) = Wt(:,:)
      end do
    end do
    do jj=1,nA
      j_ = iAct(jj)
      do ii=1,nA
        i_ = iAct(ii)
        do b_=1,nVi
          do a_=1,nVi
            Den = FP(i_,i_)+FP(j_,j_)-FP(nO+a_,nO+a_)-FP(nO+b_,nO+b_)
            V0 = G_PP(i_,nO+a_,j_,nO+b_)
            V0x = G_PP(i_,nO+b_,j_,nO+a_)
            Vp = V0+Cd(a_,b_,ii,jj)
            Vpx = V0x+Cd(b_,a_,ii,jj)
            EC = EC+(Vp*(Two*Vp-Vpx)-V0*(Two*V0-V0x))/Den
          end do
        end do
      end do
    end do
    call mma_deallocate(Fvx)
    call mma_deallocate(FgVX)
    call mma_deallocate(FgXV)
    call mma_deallocate(Wt)
    call mma_deallocate(Cd)
  end function Coupling_Dressed

  ! closed-shell RDMs over the occupied orbitals, geminals on the active ones
  subroutine SF2R12_ClosedShell(EV_,EB_,EX_,ED_,EBx_)
    use F12_RPack, only: RP_Free, RP_FromFull, RPk_Type
    real(kind=wp), intent(out) :: EV_, EB_, EX_, ED_, EBx_
    integer(kind=iwp) :: ii, jj
    real(kind=wp) :: EBT1_, EDDc_, EDDi_
    type(RPk_Type) :: Rpk
    real(kind=wp), allocatable :: D1(:,:), D2(:,:,:,:), Gai(:,:,:,:), Goo(:,:,:,:), KP(:,:), Sc_(:,:,:,:)
    logical(kind=iwp), allocatable :: lC(:)
    call mma_allocate(lC,nO,label='lC')
    call mma_allocate(D1,nO,nO,label='D1')
    call mma_allocate(D2,nO,nO,nO,nO,label='D2')
    call mma_allocate(KP,nP,nP,label='KP')
    lC(:) = .false.
    lC(iAct(1:nA)) = .true.
    D1(:,:) = Zero
    D2(:,:,:,:) = Zero
    do ii=1,nO
      D1(ii,ii) = Two
      do jj=1,nO
        D2(ii,jj,ii,jj) = D2(ii,jj,ii,jj)+Four
        D2(ii,jj,jj,ii) = D2(ii,jj,jj,ii)-Two
      end do
    end do
    ! K[D] = 2 K(closed shell)
    call F12_Sandw(FK,CP,nP,KP)
    KP(:,:) = Two*KP(:,:)
    call mma_allocate(Sc_,nO,nO,nO,nO,label='Sc_')
    call Tick(0)
    ! the Coulomb blocks used by the energy: (i x|j y) over the OBS, (i A|j k)
    call mma_allocate(Goo,nO,nOrb,nO,nOrb,label='Goo')
    call mma_allocate(Gai,nO,max(nP-nOrb,1),nO,nO,label='Gai')
    Goo(:,:,:,:) = G_PP(:,1:nOrb,:,1:nOrb)
    Gai(:,:,:,:) = Zero
    if (nP > nOrb) Gai(:,:,:,:) = G_PP(:,nOrb+1:nP,:,1:nO)
    ! the pair-symmetric packed R of the SF routines
    call RP_FromFull(R_PP,nO,nP,Rpk,'Rpk')
    call F12_SF2R12_Energy(nO,nOrb,nP,lC,D1,D2,Rpk,Goo,Gai,Y,RBP,tau,FP,KP,EV_,EB_,EX_,ED_,EBT1_,Sc_)
    call mma_deallocate(Goo)
    call mma_deallocate(Gai)
    call Tick(3)
    ! closed-shell determinant: (F-E0)|0> has no internal part, psi_S = 0
    call F12_ExactB_DD(nO,nOrb,nP,lC,D2,Rpk,FP,Sc_,EDDc_,EDDi_)
    call RP_Free(Rpk)
    call Tick(4)
    EBx_ = EBT1_+EDDc_+EDDi_
    call mma_deallocate(Sc_)
    call mma_deallocate(lC)
    call mma_deallocate(D1)
    call mma_deallocate(D2)
    call mma_deallocate(KP)
  end subroutine SF2R12_ClosedShell

  ! wall time since the last call added to TimM(k) (k = 0: only reset)
  subroutine Tick(k)
    integer(kind=iwp), intent(in) :: k
    real(kind=wp), save :: TLast = Zero
    call CWTime(TCpu,TWall)
    if (k > 0) TimM(k) = TimM(k)+TWall-TLast
    TLast = TWall
  end subroutine Tick

  ! E_S = 2 sum_{i,A} |F_iA|^2/(e_i - e_A), A: eigenvectors of the Fock
  ! matrix in the space {OBS virtuals, CABS} (all occupied orbitals i).
  ! The part without the frozen orbitals i is printed as well;
  ! MOLCAS_F12_FCSINGLES=1 uses it as the singles energy (frozen-core singles,
  ! e.g. for relativistically contracted basis sets in a non-relativistic run,
  ! where the core singles mostly repair the core HF error)
  function CABS_Singles() result(ES)
    real(kind=wp) :: ES
    integer(kind=iwp) :: aa, ii, nC
    real(kind=wp) :: ESv
    character(len=8) :: EnvS
    real(kind=wp), allocatable :: EvC(:), FC(:,:), FiA(:,:)
    nC = nP-nO
    ES = Zero
    ESv = Zero
    if (nX == 0) return
    call mma_allocate(FC,nC,nC,label='FC')
    call mma_allocate(EvC,nC,label='EvC')
    FC(:,:) = FP(nO+1:nP,nO+1:nP)
    call F12_Syev(FC,EvC)
    call mma_allocate(FiA,nO,nC,label='FiA')
    ! FP(1:nO,nO+1:nP) through the leading dimension of FP (no copy)
    call dgemm_('N','N',nO,nC,nC,One,FP(:,nO+1:nP),size(FP,1,kind=iwp),FC,nC,Zero,FiA,nO)
    do aa=1,nC
      do ii=1,nO
        ES = ES+Two*FiA(ii,aa)**2/(FP(ii,ii)-EvC(aa))
      end do
      do ii=1,nA
        ESv = ESv+Two*FiA(iAct(ii),aa)**2/(FP(iAct(ii),iAct(ii))-EvC(aa))
      end do
    end do
    write(u6,'(6x,a,f20.12)') '  CABS singles, frozen core excl.:',ESv
    call get_environment_variable('MOLCAS_F12_FCSINGLES',EnvS)
    if (EnvS(1:1) == '1') ES = ESv
    call mma_deallocate(FiA)
    call mma_deallocate(FC)
    call mma_deallocate(EvC)
  end function CABS_Singles

end subroutine F12_MP2F12_Energy

end module F12_MP2F12
