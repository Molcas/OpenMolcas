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
!  SO_Dense
!
!> @brief
!>   Dense reference implementation of the second-order (Werner-Meyer-
!>   Knowles) energy expansion for fixed CI coefficients.
!>
!> @details
!> Everything in one global orbital index (all irreps, correlated
!> orbitals; irrep by irrep: inactive, active, secondary), symmetry
!> blocks expanded. Meant for validation (finite differences) and as
!> the reference for an optimized implementation; memory n_occ^2 n_orb^2.
!>
!> Notation (Kreplin, Knowles, Werner, JCP 150, 194106 (2019)):
!>   J^kl_rs = (rs|kl), K^kl_rs = (rk|sl), k, l occupied,
!>   F^c = FI (inactive Fock), F = FI + FA,
!>   A_ri = 2 F_ri,  A_rt = sum_u FI_ru D_ut + sum_uvw (ru|vw) G_ut,vw,  A_ra = 0,
!>   E(R) = E0 + sum_rk T_rk [2 A_rk + sum_sl G^kl_rs T_sl],  T = R + R^2/2 + ...
!> with G^kl of Eqs. (13)-(16) and the 2-RDM G_tu,vx normalized as
!> E2 = 1/2 sum (tu|vx) G_tu,vx.

module SO_Dense

use Definitions, only: wp, iwp

implicit none
private

!> Orbital bookkeeping and the fixed densities
integer(kind=iwp) :: nOrbT = 0, nOcc = 0, nAct = 0
!> Typ: 0 frozen, 1 inactive, 2 active, 3 secondary
integer(kind=iwp), allocatable :: Occ(:), Act(:), OccOf(:), ActOf(:), SymOf(:), Typ(:)
real(kind=wp), allocatable :: Dact(:,:), Gam(:,:,:,:)

!> Integral-dependent quantities for the current orbitals
real(kind=wp), allocatable :: JM(:,:,:,:), KM(:,:,:,:), H(:,:), FI(:,:), FA(:,:), AM(:,:)
!> G^ql operators for the current densities: S(:,q) = sum_l GOp(:,:,q,l) X(:,l)
real(kind=wp), allocatable :: GOp(:,:,:,:)
real(kind=wp) :: E_Core = 0.0_wp, E_Cur = 0.0_wp

public :: nAct, nOrbT, SO_Dense_Free, SO_Dense_Setup, SO_E2_Integrals, SO_E2_Orbital, SO_Energy, SO_GContract, SO_Gradient, &
          SO_Gradient_T, SO_HessVec, SO_HessVec_T, SO_Orbitals, SO_Pack_H2, SO_Rotate_Integrals, SO_Second_Order, &
          SO_Hess_Diag, SO_Set_Densities, SO_Supported, SO_Unblock_D, SymOf, Typ

contains

!> Orbital maps and the densities D (RASSCF's DMAT after the CI step:
!> packed, symmetry-blocked) and P (packed RASSCF 2-RDM, global index)
subroutine SO_Dense_Setup(D,P)
  use SO_Integrals, only: nOrbSO, SO_Spaces
  use Index_Functions, only: nTri_Elem
  use Orbital_Spaces, only: nAsh, nFro, nIsh, nSym
  real(kind=wp), intent(in) :: D(*), P(*)
  integer(kind=iwp) :: iSym, r, ig
  real(kind=wp), allocatable :: Dg(:)

  call SO_Dense_Free()
  call SO_Spaces()
  nOrbT = sum(nOrbSO(1:nSym))
  nOcc = sum(nFro(1:nSym)+nIsh(1:nSym)+nAsh(1:nSym))
  nAct = sum(nAsh(1:nSym))
  allocate(Occ(nOcc),Act(max(1,nAct)),OccOf(nOrbT),ActOf(nOrbT),SymOf(nOrbT),Typ(nOrbT))
  OccOf(:) = 0
  ActOf(:) = 0
  ig = 0
  nOcc = 0
  nAct = 0
  do iSym=1,nSym
    do r=1,nOrbSO(iSym)
      ig = ig+1
      SymOf(ig) = iSym
      if (r <= nFro(iSym)) then
        Typ(ig) = 0
      else if (r <= nFro(iSym)+nIsh(iSym)) then
        Typ(ig) = 1
      else if (r <= nFro(iSym)+nIsh(iSym)+nAsh(iSym)) then
        Typ(ig) = 2
        nAct = nAct+1
        Act(nAct) = ig
        ActOf(ig) = nAct
      else
        Typ(ig) = 3
      end if
      if (Typ(ig) <= 2) then
        nOcc = nOcc+1
        Occ(nOcc) = ig
        OccOf(ig) = nOcc
      end if
    end do
  end do

  ! D is RASSCF's DMAT after the CI step, symmetry-blocked (DBLOCK)
  allocate(Dg(max(1,nTri_Elem(nAct))))
  call SO_Unblock_D(D,Dg)
  call SO_Set_Densities(Dg,P)
  deallocate(Dg)
end subroutine SO_Dense_Setup

!> Inverse of DBLOCK: the symmetry-blocked packed active 1-RDM Db (as
!> RASSCF keeps DMAT after the CI step) to the packed triangle Dg over
!> the global active index (as the solvers return it)
subroutine SO_Unblock_D(Db,Dg)
  use Index_Functions, only: iTri, nTri_Elem
  use Orbital_Spaces, only: nAsh, nSym
  use Constants, only: Zero
  real(kind=wp), intent(in) :: Db(*)
  real(kind=wp), intent(out) :: Dg(*)
  integer(kind=iwp) :: iA, iSym, iTU, nA, t, u
  nA = sum(nAsh(1:nSym))
  Dg(1:nTri_Elem(nA)) = Zero
  iA = 0
  iTU = 0
  do iSym=1,nSym
    do t=1,nAsh(iSym)
      do u=1,t
        iTU = iTU+1
        Dg(iTri(iA+t,iA+u)) = Db(iTU)
      end do
    end do
    iA = iA+nAsh(iSym)
  end do
end subroutine SO_Unblock_D

!> New densities D (packed triangle) and P (packed RASSCF 2-RDM); with
!> integrals present, FA, A and the energy are updated (no new integrals)
subroutine SO_Set_Densities(D,P)
  use Index_Functions, only: iTri
  use Constants, only: Zero
  real(kind=wp), intent(in) :: D(*), P(*)
  integer(kind=iwp) :: t, u, v, x, ntu, nvx
  real(kind=wp) :: Fac

  if (.not. allocated(Dact)) &
    allocate(Dact(max(1,nAct),max(1,nAct)),Gam(max(1,nAct),max(1,nAct),max(1,nAct),max(1,nAct)))
  Dact(:,:) = Zero
  Gam(:,:,:,:) = Zero
  do t=1,nAct
    do u=1,nAct
      Dact(t,u) = D(iTri(t,u))
    end do
  end do
  ! the RASSCF packing of the 2-RDM (see PMAT_RASSCF): with tu = (t,u),
  ! vx = (v,x), p = P((tu,vx)), the element used against (tu|vx) for
  ! v>=x is X = Fac*p (Fac = 2, or for tu < vx: 4 if t=u, v/=x; 1 if
  ! t/=u, v=x); G_tu,vx = X/2 for v/=x, X for v=x.
  do t=1,nAct
    do u=1,nAct
      ntu = iTri(t,u)
      do v=1,nAct
        do x=1,nAct
          nvx = iTri(v,x)
          Fac = 2.0_wp
          if (ntu < nvx) then
            if ((t == u) .and. (v /= x)) then
              Fac = 4.0_wp
            else if ((t /= u) .and. (v == x)) then
              Fac = 1.0_wp
            end if
          end if
          if (v /= x) Fac = 0.5_wp*Fac
          Gam(t,u,v,x) = Fac*P(iTri(ntu,nvx))
        end do
      end do
    end do
  end do
  if (allocated(JM)) call SO_Derived()
end subroutine SO_Set_Densities

!> Integrals for the orbitals CMO, then FI, FA, A and the energy (fixed densities)
subroutine SO_Orbitals(CMO)
  use SO_Integrals, only: nOrbSO, SO_Get_J, SO_Get_K, SO_Integrals_Free, SO_Transform
  use Orbital_Spaces, only: nBas, nSym, nTot2
  use Symmetry_Info, only: Mul
  use OneDat, only: sNoNuc, sNoOri
  use Index_Functions, only: nTri_Elem
  use stdalloc, only: mma_allocate, mma_deallocate
  use Constants, only: Zero, One, Two
  real(kind=wp), intent(in) :: CMO(nTot2)
  integer(kind=iwp) :: i, iC, iComp, iOff(8), iOffC, iOffT, iOpt, iRc, iSyLbl, iSym, iSymK, iSymL, iSymR, iSymS, k, kg, l, lg, &
                       MaxOrb, nB, nO
  real(kind=wp), allocatable :: Blk(:,:), HAO(:), Sq(:,:), Tmp(:,:)
  character(len=8) :: Label

  iOff(1) = 0
  do iSym=2,nSym
    iOff(iSym) = iOff(iSym-1)+nOrbSO(iSym-1)
  end do
  if (allocated(JM)) deallocate(JM,KM,H,FI,FA,AM)
  if (allocated(GOp)) deallocate(GOp)
  allocate(JM(nOrbT,nOrbT,nOcc,nOcc),KM(nOrbT,nOrbT,nOcc,nOcc),H(nOrbT,nOrbT),FI(nOrbT,nOrbT),FA(nOrbT,nOrbT),AM(nOrbT,nOrbT))
  JM(:,:,:,:) = Zero
  KM(:,:,:,:) = Zero

  call SO_Transform(CMO)
  MaxOrb = max(1,maxval(nOrbSO(1:nSym)))
  call mma_allocate(Blk,MaxOrb,MaxOrb,Label='Blk')
  do kg=1,nOcc
    k = Occ(kg)
    iSymK = SymOf(k)
    do lg=1,nOcc
      l = Occ(lg)
      iSymL = SymOf(l)
      do iSymR=1,nSym
        ! J^kl_rs = (rs|kl): Sym(r) x Sym(s) = Sym(k) x Sym(l)
        iSymS = Mul(Mul(iSymK,iSymL),iSymR)
        if ((nOrbSO(iSymR) > 0) .and. (nOrbSO(iSymS) > 0)) then
          call SO_Get_J(iSymR,iSymS,iSymK,iSymL,k-iOff(iSymK),l-iOff(iSymL),Blk(1:nOrbSO(iSymR),1:nOrbSO(iSymS)))
          JM(iOff(iSymR)+1:iOff(iSymR)+nOrbSO(iSymR),iOff(iSymS)+1:iOff(iSymS)+nOrbSO(iSymS),kg,lg) = &
            Blk(1:nOrbSO(iSymR),1:nOrbSO(iSymS))
        end if
        ! K^kl_rs = (rk|sl): Sym(r) x Sym(k) = Sym(s) x Sym(l)
        iSymS = Mul(Mul(iSymR,iSymK),iSymL)
        if ((nOrbSO(iSymR) > 0) .and. (nOrbSO(iSymS) > 0)) then
          call SO_Get_K(iSymR,iSymS,iSymK,iSymL,k-iOff(iSymK),l-iOff(iSymL),Blk(1:nOrbSO(iSymR),1:nOrbSO(iSymS)))
          KM(iOff(iSymR)+1:iOff(iSymR)+nOrbSO(iSymR),iOff(iSymS)+1:iOff(iSymS)+nOrbSO(iSymS),kg,lg) = &
            Blk(1:nOrbSO(iSymR),1:nOrbSO(iSymS))
        end if
      end do
    end do
  end do
  call mma_deallocate(Blk)
  call SO_Integrals_Free()

  ! one-electron Hamiltonian in the MO basis
  H(:,:) = Zero
  call mma_allocate(HAO,sum(nTri_Elem(nBas(1:nSym)))+4,Label='HAO')
  iRc = -1
  iOpt = ibset(ibset(0,sNoOri),sNoNuc)
  iComp = 1
  iSyLbl = 1
  Label = 'OneHam'
  call RdOne(iRc,iOpt,Label,iComp,HAO,iSyLbl)
  if (iRc /= 0) call Abend()
  iOffT = 0
  iOffC = 0
  do iSym=1,nSym
    nB = nBas(iSym)
    nO = nOrbSO(iSym)
    if (nO > 0) then
      call mma_allocate(Sq,nB,nB,Label='Sq')
      call mma_allocate(Tmp,nB,nO,Label='Tmp')
      call Square(HAO(iOffT+1),Sq,1,nB,nB)
      iC = iOffC+1
      call DGEMM_('N','N',nB,nO,nB,One,Sq,nB,CMO(iC),nB,Zero,Tmp,nB)
      call DGEMM_('T','N',nO,nO,nB,One,CMO(iC),nB,Tmp,nB,Zero,H(iOff(iSym)+1,iOff(iSym)+1),nOrbT)
      call mma_deallocate(Sq)
      call mma_deallocate(Tmp)
    end if
    iOffT = iOffT+nTri_Elem(nB)
    iOffC = iOffC+nB**2
  end do
  call mma_deallocate(HAO)

  ! FI = h + sum_i (2 J^ii - K^ii)
  FI(:,:) = H(:,:)
  do kg=1,nOcc
    i = Occ(kg)
    if (Typ(i) <= 1) FI(:,:) = FI(:,:)+Two*JM(:,:,kg,kg)-KM(:,:,kg,kg)
  end do
  call SO_Derived()
end subroutine SO_Orbitals

!> FA, A and the energies from the integrals and the current densities
subroutine SO_Derived()
  use Constants, only: Zero, Half, Two
  integer(kind=iwp) :: i, kg, t, u, v, w
  real(kind=wp) :: PotNuc

  ! FA = sum_tu D_tu (J^tu - K^tu/2)
  FA(:,:) = Zero
  do t=1,nAct
    do u=1,nAct
      FA(:,:) = FA(:,:)+Dact(t,u)*(JM(:,:,OccOf(Act(t)),OccOf(Act(u)))-Half*KM(:,:,OccOf(Act(t)),OccOf(Act(u))))
    end do
  end do

  ! A matrix
  AM(:,:) = Zero
  do kg=1,nOcc
    i = Occ(kg)
    if (Typ(i) <= 1) AM(:,i) = Two*(FI(:,i)+FA(:,i))
  end do
  do t=1,nAct
    do u=1,nAct
      AM(:,Act(t)) = AM(:,Act(t))+FI(:,Act(u))*Dact(u,t)
      do v=1,nAct
        do w=1,nAct
          ! (ru|vw) = J^vw_ru
          AM(:,Act(t)) = AM(:,Act(t))+JM(:,Act(u),OccOf(Act(v)),OccOf(Act(w)))*Gam(u,t,v,w)
        end do
      end do
    end do
  end do

  ! energy for the fixed densities
  call Get_dScalar('PotNuc',PotNuc)
  E_Cur = PotNuc
  do kg=1,nOcc
    i = Occ(kg)
    if (Typ(i) <= 1) E_Cur = E_Cur+H(i,i)+FI(i,i)
  end do
  E_Core = E_Cur
  do t=1,nAct
    do u=1,nAct
      E_Cur = E_Cur+FI(Act(t),Act(u))*Dact(t,u)
      do v=1,nAct
        do w=1,nAct
          E_Cur = E_Cur+Half*JM(Act(t),Act(u),OccOf(Act(v)),OccOf(Act(w)))*Gam(t,u,v,w)
        end do
      end do
    end do
  end do
  call SO_Build_GOp()
end subroutine SO_Derived

function SO_Energy() result(E)
  real(kind=wp) :: E
  E = E_Cur
end function SO_Energy

!> g_pq = dE/dR_pq (p > q) at R = 0, stored antisymmetric: g = 2 (A - A^T)
subroutine SO_Gradient(G)
  real(kind=wp), intent(out) :: G(nOrbT,nOrbT)
  G(:,:) = 2.0_wp*(AM(:,:)-transpose(AM(:,:)))
end subroutine SO_Gradient

!> The G^ql operators (Eqs. 13-16, KKW-I) for the current integrals and
!> densities, as matrices GOp(:,:,q,l) with S(:,q) = sum_l GOp(:,:,q,l) X(:,l)
subroutine SO_Build_GOp()
  use Constants, only: Zero, Two, Four
  real(kind=wp), allocatable :: F(:,:)
  integer(kind=iwp) :: q, l, qg, lg, t, u, v, w, vg
  real(kind=wp) :: Fac

  if (.not. allocated(GOp)) allocate(GOp(nOrbT,nOrbT,nOcc,nOcc))
  allocate(F(nOrbT,nOrbT))
  F(:,:) = FI(:,:)+FA(:,:)
  do qg=1,nOcc
    q = Occ(qg)
    do lg=1,nOcc
      l = Occ(lg)
      if ((Typ(q) <= 1) .and. (Typ(l) <= 1)) then
        ! G^ij = 2 [F delta_ij + L^ij],  L^ij_ps = 4 K^ij_ps - K^ij_sp - J^ij_ps
        GOp(:,:,qg,lg) = Two*(Four*KM(:,:,qg,lg)-transpose(KM(:,:,qg,lg))-JM(:,:,qg,lg))
        if (q == l) GOp(:,:,qg,lg) = GOp(:,:,qg,lg)+Two*F(:,:)
      else if ((Typ(q) == 2) .and. (Typ(l) <= 1)) then
        ! G^tj_ps = sum_v D_tv L^vj_ps
        t = ActOf(q)
        GOp(:,:,qg,lg) = Zero
        do v=1,nAct
          vg = OccOf(Act(v))
          GOp(:,:,qg,lg) = GOp(:,:,qg,lg)+Dact(t,v)*(Four*KM(:,:,vg,lg)-transpose(KM(:,:,vg,lg))-JM(:,:,vg,lg))
        end do
      else if ((Typ(q) <= 1) .and. (Typ(l) == 2)) then
        ! G^jt_ps = G^tj_sp
        t = ActOf(l)
        GOp(:,:,qg,lg) = Zero
        do v=1,nAct
          vg = OccOf(Act(v))
          GOp(:,:,qg,lg) = GOp(:,:,qg,lg)+Dact(t,v)*(Four*transpose(KM(:,:,vg,qg))-KM(:,:,vg,qg)-transpose(JM(:,:,vg,qg)))
        end do
      else
        ! G^tu_ps = FI_ps D_tu + sum_vw [J^vw_ps G_tu,vw + 2 K^vw_ps G_tv,uw]
        t = ActOf(q)
        u = ActOf(l)
        GOp(:,:,qg,lg) = FI(:,:)*Dact(t,u)
        do v=1,nAct
          do w=1,nAct
            Fac = Gam(t,u,v,w)
            if (Fac /= Zero) GOp(:,:,qg,lg) = GOp(:,:,qg,lg)+Fac*JM(:,:,OccOf(Act(v)),OccOf(Act(w)))
            Fac = Gam(t,v,u,w)
            if (Fac /= Zero) GOp(:,:,qg,lg) = GOp(:,:,qg,lg)+Two*Fac*KM(:,:,OccOf(Act(v)),OccOf(Act(w)))
          end do
        end do
      end if
    end do
  end do
  deallocate(F)
end subroutine SO_Build_GOp

!> S(:,q) = sum_l G^ql X(:,l), q, l occupied (S(:,a) = 0 for secondary a);
!> with S(T) the matrix B = A + S(T) of Eq. (19)
subroutine SO_GContract(X,S)
  use Constants, only: Zero, One
  real(kind=wp), intent(in) :: X(nOrbT,nOrbT)
  real(kind=wp), intent(out) :: S(nOrbT,nOrbT)
  integer(kind=iwp) :: qg, lg

  S(:,:) = Zero
  do qg=1,nOcc
    do lg=1,nOcc
      call DGEMV_('N',nOrbT,nOrbT,One,GOp(:,:,qg,lg),nOrbT,X(:,Occ(lg)),1,One,S(:,Occ(qg)),1)
    end do
  end do
end subroutine SO_GContract

!> Diagonal of the orbital Hessian at U = 1 for the rotations (Lp(i),Lq(i)),
!> Lq occupied, as used in the AH matrix (HR(p,q) for R = E_pq - E_qp):
!> -2 (A_pp + A_qq) + 2 [G^qq_pp - G^qp_pq - G^pq_qp + G^pp_qq] (p terms if p occupied)
subroutine SO_Hess_Diag(nP,Lp,Lq,Dg)
  use Constants, only: Two
  integer(kind=iwp), intent(in) :: nP, Lp(nP), Lq(nP)
  real(kind=wp), intent(out) :: Dg(nP)
  integer(kind=iwp) :: i, p, q, pg, qg
  do i=1,nP
    p = Lp(i)
    q = Lq(i)
    pg = OccOf(p)
    qg = OccOf(q)
    Dg(i) = -Two*(AM(p,p)+AM(q,q))+Two*GOp(p,p,qg,qg)
    if (pg > 0) Dg(i) = Dg(i)+Two*(GOp(q,q,pg,pg)-GOp(p,q,qg,pg)-GOp(q,p,pg,qg))
  end do
end subroutine SO_Hess_Diag

!> HR = Hessian times the rotation R (antisymmetric), as an antisymmetric
!> matrix: Y = A R^T + R^T A + 2 sum_ls G^ql_ps R_sl,  HR = Y - Y^T
subroutine SO_HessVec(R,HR)
  use Constants, only: One, Two
  real(kind=wp), intent(in) :: R(nOrbT,nOrbT)
  real(kind=wp), intent(out) :: HR(nOrbT,nOrbT)
  real(kind=wp), allocatable :: Y(:,:), S(:,:)

  allocate(Y(nOrbT,nOrbT),S(nOrbT,nOrbT))
  call SO_GContract(R,S)
  Y(:,:) = Two*S(:,:)
  call DGEMM_('N','T',nOrbT,nOrbT,nOrbT,One,AM,nOrbT,R,nOrbT,One,Y,nOrbT)
  call DGEMM_('T','N',nOrbT,nOrbT,nOrbT,One,R,nOrbT,AM,nOrbT,One,Y,nOrbT)
  HR(:,:) = Y(:,:)-transpose(Y(:,:))
  deallocate(Y,S)
end subroutine SO_HessVec

!> E^(2)(T) of Eq. (9) for fixed densities: E0 + sum_rk T_rk [2 A_rk + sum_sl G^kl_rs T_sl]
function SO_E2_Orbital(T) result(E2)
  use Constants, only: Two
  real(kind=wp), intent(in) :: T(nOrbT,nOrbT)
  real(kind=wp) :: E2
  real(kind=wp), allocatable :: S(:,:)
  allocate(S(nOrbT,nOrbT))
  call SO_GContract(T,S)
  E2 = E_Cur+sum(T(:,:)*(Two*AM(:,:)+S(:,:)))
  deallocate(S)
end function SO_E2_Orbital

!> Second-order active-space Hamiltonian for U = 1 + T, Eqs. (22)-(24):
!> core energy Ec2 (with the nuclear repulsion), one-electron Fc2(t,u)
!> and two-electron G2(t,u,v,w) = (tu|vw)^(2), active indices
subroutine SO_Second_Order(Tm,Ec2,Fc2,G2)
  use Constants, only: Zero, One, Two, Four
  real(kind=wp), intent(in) :: Tm(nOrbT,nOrbT)
  real(kind=wp), intent(out) :: Ec2, Fc2(nAct,nAct), G2(nAct,nAct,nAct,nAct)
  real(kind=wp), allocatable :: Um(:,:), M(:,:), Wm(:,:), Lm(:,:), X(:,:,:,:)
  integer(kind=iwp) :: i, j, ig, jg, t, u, v, w, tg, ug, vg, k

  allocate(Um(nOrbT,nOrbT),M(nOrbT,nOrbT),Wm(nOrbT,nOrbT),Lm(nOrbT,nOrbT),X(nAct,nAct,nAct,nAct))
  Um(:,:) = Tm(:,:)
  do k=1,nOrbT
    Um(k,k) = Um(k,k)+One
  end do

  ! Eq. (22): Ec2 = Ec + 4 sum_i [F^c T]_ii + 2 sum_ij [T^T (F^c delta_ij + L^ij) T]_ij
  Ec2 = E_Core
  do ig=1,nOcc
    i = Occ(ig)
    if (Typ(i) > 1) cycle
    Ec2 = Ec2+Four*dot_product(FI(i,:),Tm(:,i))
    do jg=1,nOcc
      j = Occ(jg)
      if (Typ(j) > 1) cycle
      Lm(:,:) = Four*KM(:,:,ig,jg)-transpose(KM(:,:,ig,jg))-JM(:,:,ig,jg)
      if (i == j) Lm(:,:) = Lm(:,:)+FI(:,:)
      ! [T^T Lm T]_ij = Tm(:,i)^T Lm Tm(:,j)
      Ec2 = Ec2+Two*dot_product(Tm(:,i),matvec(Lm,Tm(:,j)))
    end do
  end do

  ! Eq. (23)
  do t=1,nAct
    tg = OccOf(Act(t))
    do u=1,nAct
      ug = OccOf(Act(u))
      Fc2(t,u) = dot_product(Um(:,Act(t)),matvec(FI,Um(:,Act(u))))
      do ig=1,nOcc
        i = Occ(ig)
        if (Typ(i) > 1) cycle
        Fc2(t,u) = Fc2(t,u)+Two*(dot_product(Um(:,i),matvec(JM(:,:,tg,ug),Um(:,i)))-JM(i,i,tg,ug)) &
                   -(dot_product(Um(:,i),matvec(KM(:,:,tg,ug),Um(:,i)))-KM(i,i,tg,ug))
        ! (T^T L^ui Tm)_ti + (T^T L^ti Tm)_ui
        Lm(:,:) = Four*KM(:,:,ug,ig)-transpose(KM(:,:,ug,ig))-JM(:,:,ug,ig)
        Fc2(t,u) = Fc2(t,u)+dot_product(Tm(:,Act(t)),matvec(Lm,Tm(:,i)))
        Lm(:,:) = Four*KM(:,:,tg,ig)-transpose(KM(:,:,tg,ig))-JM(:,:,tg,ig)
        Fc2(t,u) = Fc2(t,u)+dot_product(Tm(:,Act(u)),matvec(Lm,Tm(:,i)))
      end do
    end do
  end do

  ! Eq. (24)
  do t=1,nAct
    tg = OccOf(Act(t))
    do v=1,nAct
      vg = OccOf(Act(v))
      ! X(t,u,v,w) = (T^T K^tv Tm)_uw
      M(:,:) = KM(:,:,tg,vg)
      call DGEMM_('N','N',nOrbT,nOrbT,nOrbT,One,M,nOrbT,Tm,nOrbT,Zero,Wm,nOrbT)
      call DGEMM_('T','N',nOrbT,nOrbT,nOrbT,One,Tm,nOrbT,Wm,nOrbT,Zero,M,nOrbT)
      do u=1,nAct
        do w=1,nAct
          X(t,u,v,w) = M(Act(u),Act(w))
        end do
      end do
    end do
  end do
  ! G2 = -(tu|vw) + (U^T J^vw Um)_tu + (U^T J^tu Um)_vw, then the K terms
  call Fix_J_Terms()
  do t=1,nAct
    do u=1,nAct
      do v=1,nAct
        do w=1,nAct
          G2(t,u,v,w) = G2(t,u,v,w)+X(t,u,v,w)+X(u,t,v,w)+X(t,u,w,v)+X(u,t,w,v)
        end do
      end do
    end do
  end do
  deallocate(Um,M,Wm,Lm,X)

contains

  !> G2 = -(tu|vw) + (U^T J^vw Um)_tu + (U^T J^tu Um)_vw
  subroutine Fix_J_Terms()
    real(kind=wp), allocatable :: UJU(:,:,:,:)
    integer(kind=iwp) :: a, b, c, d
    allocate(UJU(nAct,nAct,nAct,nAct))
    do c=1,nAct
      do d=1,nAct
        call DGEMM_('N','N',nOrbT,nOrbT,nOrbT,One,JM(:,:,OccOf(Act(c)),OccOf(Act(d))),nOrbT,Um,nOrbT,Zero,Wm,nOrbT)
        call DGEMM_('T','N',nOrbT,nOrbT,nOrbT,One,Um,nOrbT,Wm,nOrbT,Zero,M,nOrbT)
        do a=1,nAct
          do b=1,nAct
            UJU(a,b,c,d) = M(Act(a),Act(b))
          end do
        end do
      end do
    end do
    do a=1,nAct
      do b=1,nAct
        do c=1,nAct
          do d=1,nAct
            G2(a,b,c,d) = -JM(Act(a),Act(b),OccOf(Act(c)),OccOf(Act(d)))+UJU(a,b,c,d)+UJU(c,d,a,b)
          end do
        end do
      end do
    end do
    deallocate(UJU)
  end subroutine Fix_J_Terms

  function matvec(A,x) result(y)
    real(kind=wp), intent(in) :: A(:,:), x(:)
    real(kind=wp) :: y(size(A,1))
    call DGEMV_('N',size(A,1),size(A,2),One,A,size(A,1),x,1,Zero,y,1)
  end function matvec

end subroutine SO_Second_Order

!> E^(2)(T) from the second-order active-space Hamiltonian, Eq. (25)
function SO_E2_Integrals(T) result(E2)
  use Constants, only: Half
  real(kind=wp), intent(in) :: T(nOrbT,nOrbT)
  real(kind=wp) :: E2, Ec2
  real(kind=wp), allocatable :: Fc2(:,:), G2(:,:,:,:)
  allocate(Fc2(nAct,nAct),G2(nAct,nAct,nAct,nAct))
  call SO_Second_Order(T,Ec2,Fc2,G2)
  E2 = Ec2+sum(Fc2(:,:)*Dact(1:nAct,1:nAct))+Half*sum(G2(:,:,:,:)*Gam(1:nAct,1:nAct,1:nAct,1:nAct))
  deallocate(Fc2,G2)
end function SO_E2_Integrals

!> Gradient at U = 1 + T for the current densities: B = A + S(T),
!> At = U^T B, G = 2 (At - At^T) (Eq. 35)
subroutine SO_Gradient_T(Um,G,At)
  use Constants, only: Zero, One, Two
  real(kind=wp), intent(in) :: Um(nOrbT,nOrbT)
  real(kind=wp), intent(out) :: G(nOrbT,nOrbT), At(nOrbT,nOrbT)
  real(kind=wp), allocatable :: Tm(:,:), Bm(:,:)
  integer(kind=iwp) :: k
  allocate(Tm(nOrbT,nOrbT),Bm(nOrbT,nOrbT))
  Tm(:,:) = Um(:,:)
  do k=1,nOrbT
    Tm(k,k) = Tm(k,k)-One
  end do
  call SO_GContract(Tm,Bm)
  Bm(:,:) = Bm(:,:)+AM(:,:)
  call DGEMM_('T','N',nOrbT,nOrbT,nOrbT,One,Um,nOrbT,Bm,nOrbT,Zero,At,nOrbT)
  G(:,:) = Two*(At(:,:)-transpose(At(:,:)))
  deallocate(Tm,Bm)
end subroutine SO_Gradient_T

!> Hessian times R at U (At from SO_Gradient_T):
!> Y = At R^T + R^T At + 2 U^T S(U R),  HR = Y - Y^T
subroutine SO_HessVec_T(Um,At,R,HR)
  use Constants, only: Zero, One, Two
  real(kind=wp), intent(in) :: Um(nOrbT,nOrbT), At(nOrbT,nOrbT), R(nOrbT,nOrbT)
  real(kind=wp), intent(out) :: HR(nOrbT,nOrbT)
  real(kind=wp), allocatable :: X(:,:), Sx(:,:), Y(:,:)
  allocate(X(nOrbT,nOrbT),Sx(nOrbT,nOrbT),Y(nOrbT,nOrbT))
  call DGEMM_('N','N',nOrbT,nOrbT,nOrbT,One,Um,nOrbT,R,nOrbT,Zero,X,nOrbT)
  call SO_GContract(X,Sx)
  call DGEMM_('T','N',nOrbT,nOrbT,nOrbT,Two,Um,nOrbT,Sx,nOrbT,Zero,Y,nOrbT)
  call DGEMM_('N','T',nOrbT,nOrbT,nOrbT,One,At,nOrbT,R,nOrbT,One,Y,nOrbT)
  call DGEMM_('T','N',nOrbT,nOrbT,nOrbT,One,R,nOrbT,At,nOrbT,One,Y,nOrbT)
  HR(:,:) = Y(:,:)-transpose(Y(:,:))
  deallocate(X,Sx,Y)
end subroutine SO_HessVec_T

!> The second-order active-space Hamiltonian in the formats of the CI
!> solvers of RASSCF: h1 packed triangle (global active index) with the
!> core energy spread over the diagonal (E_core/N_el, as SGFCIN), g2 =
!> TUVX packed (tu,vx), and the core energy
subroutine SO_Pack_H2(Tm,nEl,h1,g2,Ec2)
  use Index_Functions, only: iTri, nTri_Elem
  real(kind=wp), intent(in) :: Tm(nOrbT,nOrbT)
  integer(kind=iwp), intent(in) :: nEl
  real(kind=wp), intent(out) :: h1(nTri_Elem(nAct)), g2(nTri_Elem(nTri_Elem(nAct))), Ec2
  real(kind=wp), allocatable :: Fc2(:,:), G2f(:,:,:,:)
  integer(kind=iwp) :: t, u, v, x
  allocate(Fc2(nAct,nAct),G2f(nAct,nAct,nAct,nAct))
  call SO_Second_Order(Tm,Ec2,Fc2,G2f)
  do t=1,nAct
    do u=1,t
      h1(iTri(t,u)) = 0.5_wp*(Fc2(t,u)+Fc2(u,t))
    end do
    if (nEl > 0) h1(iTri(t,t)) = h1(iTri(t,t))+Ec2/real(nEl,kind=wp)
  end do
  do t=1,nAct
    do u=1,t
      do v=1,nAct
        do x=1,v
          if (iTri(v,x) > iTri(t,u)) cycle
          g2(iTri(iTri(t,u),iTri(v,x))) = G2f(t,u,v,x)
        end do
      end do
    end do
  end do
  deallocate(Fc2,G2f)
end subroutine SO_Pack_H2

!> Rotate the orbitals of the stored integrals: C <- C Um, with Um
!> mixing occupied orbitals only among themselves (Um(occ,sec) = 0), so
!> that J^kl and K^kl stay complete (Eq. 27); then FI, FA, A, energy
subroutine SO_Rotate_Integrals(Um)
  use Constants, only: Zero, One, Two
  real(kind=wp), intent(in) :: Um(nOrbT,nOrbT)
  real(kind=wp), allocatable :: Uo(:,:), Wm(:,:), Tmp4(:,:,:,:)
  integer(kind=iwp) :: kg, lg, mg, ng, i
  allocate(Uo(nOcc,nOcc),Wm(nOrbT,nOrbT),Tmp4(nOrbT,nOrbT,nOcc,nOcc))
  do kg=1,nOcc
    do lg=1,nOcc
      Uo(kg,lg) = Um(Occ(kg),Occ(lg))
    end do
  end do
  ! r, s indices: J' = U^T J U for every (k,l)
  do kg=1,nOcc
    do lg=1,nOcc
      call DGEMM_('N','N',nOrbT,nOrbT,nOrbT,One,JM(:,:,kg,lg),nOrbT,Um,nOrbT,Zero,Wm,nOrbT)
      call DGEMM_('T','N',nOrbT,nOrbT,nOrbT,One,Um,nOrbT,Wm,nOrbT,Zero,JM(:,:,kg,lg),nOrbT)
      call DGEMM_('N','N',nOrbT,nOrbT,nOrbT,One,KM(:,:,kg,lg),nOrbT,Um,nOrbT,Zero,Wm,nOrbT)
      call DGEMM_('T','N',nOrbT,nOrbT,nOrbT,One,Um,nOrbT,Wm,nOrbT,Zero,KM(:,:,kg,lg),nOrbT)
    end do
  end do
  ! k, l indices
  Tmp4(:,:,:,:) = Zero
  do kg=1,nOcc
    do lg=1,nOcc
      do mg=1,nOcc
        do ng=1,nOcc
          if (Uo(mg,kg)*Uo(ng,lg) /= Zero) Tmp4(:,:,kg,lg) = Tmp4(:,:,kg,lg)+Uo(mg,kg)*Uo(ng,lg)*JM(:,:,mg,ng)
        end do
      end do
    end do
  end do
  JM(:,:,:,:) = Tmp4(:,:,:,:)
  Tmp4(:,:,:,:) = Zero
  do kg=1,nOcc
    do lg=1,nOcc
      do mg=1,nOcc
        do ng=1,nOcc
          if (Uo(mg,kg)*Uo(ng,lg) /= Zero) Tmp4(:,:,kg,lg) = Tmp4(:,:,kg,lg)+Uo(mg,kg)*Uo(ng,lg)*KM(:,:,mg,ng)
        end do
      end do
    end do
  end do
  KM(:,:,:,:) = Tmp4(:,:,:,:)
  call DGEMM_('N','N',nOrbT,nOrbT,nOrbT,One,H,nOrbT,Um,nOrbT,Zero,Wm,nOrbT)
  call DGEMM_('T','N',nOrbT,nOrbT,nOrbT,One,Um,nOrbT,Wm,nOrbT,Zero,H,nOrbT)
  FI(:,:) = H(:,:)
  do kg=1,nOcc
    i = Occ(kg)
    if (Typ(i) <= 1) FI(:,:) = FI(:,:)+Two*JM(:,:,kg,kg)-KM(:,:,kg,kg)
  end do
  call SO_Derived()
  deallocate(Uo,Wm,Tmp4)
end subroutine SO_Rotate_Integrals

!> Can the dense second-order code handle this calculation? (CASSCF only;
!> Cholesky with symmetry stops in the transformation of transform_util)
function SO_Supported() result(Res)
  use CI_Input, only: iDoGas, NRS1, NRS3
  use Orbital_Spaces, only: nSym
  use Definitions, only: u6
  logical(kind=iwp) :: Res
  logical(kind=iwp), save :: Told = .false.
  Res = .true.
  if (iDoGas .or. any(NRS1(1:nSym) > 0) .or. any(NRS3(1:nSym) > 0)) Res = .false.
  if ((.not. Res) .and. (.not. Told)) then
    write(u6,'(1X,A)') 'Second-order development step: RAS/GAS spaces are not supported; super-CI is used'
    Told = .true.
  end if
end function SO_Supported


subroutine SO_Dense_Free()
  if (allocated(Occ)) deallocate(Occ,Act,OccOf,ActOf,SymOf,Typ)
  if (allocated(Dact)) deallocate(Dact,Gam)
  if (allocated(JM)) deallocate(JM,KM,H,FI,FA,AM)
  if (allocated(GOp)) deallocate(GOp)
  nOrbT = 0
  nOcc = 0
  nAct = 0
end subroutine SO_Dense_Free

end module SO_Dense
