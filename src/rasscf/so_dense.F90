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
integer(kind=iwp), allocatable :: Occ(:), Act(:), OccOf(:), ActOf(:), SymOf(:), Typ(:)  ! Typ: 1 inactive, 2 active, 3 secondary
real(kind=wp), allocatable :: Dact(:,:), Gam(:,:,:,:)

!> Integral-dependent quantities for the current orbitals
real(kind=wp), allocatable :: JM(:,:,:,:), KM(:,:,:,:), H(:,:), FI(:,:), FA(:,:), AM(:,:)
real(kind=wp) :: E_Cur = 0.0_wp

public :: SO_Dense_Free, SO_Dense_Setup, SO_Energy, SO_Gradient, SO_HessVec, SO_Orbitals, nOrbT, Typ, SymOf

contains

!> Orbital maps and the densities D (packed triangle, global active
!> index) and P (packed RASSCF 2-RDM)
subroutine SO_Dense_Setup(D,P)
  use Orbital_Spaces, only: nAsh, nIsh, nOrb, nSym
  use Index_Functions, only: iTri
  use Constants, only: Zero
  real(kind=wp), intent(in) :: D(*), P(*)
  integer(kind=iwp) :: iSym, r, ig, t, u, v, x, ntu, nvx
  real(kind=wp) :: Fac

  call SO_Dense_Free()
  nOrbT = sum(nOrb(1:nSym))
  nOcc = sum(nIsh(1:nSym)+nAsh(1:nSym))
  nAct = sum(nAsh(1:nSym))
  allocate(Occ(nOcc),Act(max(1,nAct)),OccOf(nOrbT),ActOf(nOrbT),SymOf(nOrbT),Typ(nOrbT))
  OccOf(:) = 0
  ActOf(:) = 0
  ig = 0
  nOcc = 0
  nAct = 0
  do iSym=1,nSym
    do r=1,nOrb(iSym)
      ig = ig+1
      SymOf(ig) = iSym
      if (r <= nIsh(iSym)) then
        Typ(ig) = 1
      else if (r <= nIsh(iSym)+nAsh(iSym)) then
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
end subroutine SO_Dense_Setup

!> Integrals for the orbitals CMO, then FI, FA, A and the energy (fixed densities)
subroutine SO_Orbitals(CMO)
  use SO_Integrals, only: SO_Get_J, SO_Get_K, SO_Integrals_Free, SO_Transform
  use Orbital_Spaces, only: nBas, nFro, nIsh, nOrb, nSym, nTot2
  use Symmetry_Info, only: Mul
  use OneDat, only: sNoNuc, sNoOri
  use Index_Functions, only: nTri_Elem
  use stdalloc, only: mma_allocate, mma_deallocate
  use Constants, only: Zero, One, Half, Two
  real(kind=wp), intent(in) :: CMO(nTot2)
  integer(kind=iwp) :: i, iC, iComp, iOff(8), iOffC, iOffT, iOpt, iRc, iSyLbl, iSym, iSymK, iSymL, iSymR, iSymS, k, kg, l, lg, &
                       MaxOrb, nB, nO, t, u, v, w
  real(kind=wp) :: PotNuc
  real(kind=wp), allocatable :: Blk(:,:), HAO(:), Sq(:,:), Tmp(:,:)
  character(len=8) :: Label

  iOff(1) = 0
  do iSym=2,nSym
    iOff(iSym) = iOff(iSym-1)+nOrb(iSym-1)
  end do
  if (allocated(JM)) deallocate(JM,KM,H,FI,FA,AM)
  allocate(JM(nOrbT,nOrbT,nOcc,nOcc),KM(nOrbT,nOrbT,nOcc,nOcc),H(nOrbT,nOrbT),FI(nOrbT,nOrbT),FA(nOrbT,nOrbT),AM(nOrbT,nOrbT))
  JM(:,:,:,:) = Zero
  KM(:,:,:,:) = Zero

  call SO_Transform(CMO)
  MaxOrb = max(1,maxval(nOrb(1:nSym)))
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
        if ((nOrb(iSymR) > 0) .and. (nOrb(iSymS) > 0)) then
          call SO_Get_J(iSymR,iSymS,iSymK,iSymL,k-iOff(iSymK),l-iOff(iSymL),Blk(1:nOrb(iSymR),1:nOrb(iSymS)))
          JM(iOff(iSymR)+1:iOff(iSymR)+nOrb(iSymR),iOff(iSymS)+1:iOff(iSymS)+nOrb(iSymS),kg,lg) = &
            Blk(1:nOrb(iSymR),1:nOrb(iSymS))
        end if
        ! K^kl_rs = (rk|sl): Sym(r) x Sym(k) = Sym(s) x Sym(l)
        iSymS = Mul(Mul(iSymR,iSymK),iSymL)
        if ((nOrb(iSymR) > 0) .and. (nOrb(iSymS) > 0)) then
          call SO_Get_K(iSymR,iSymS,iSymK,iSymL,k-iOff(iSymK),l-iOff(iSymL),Blk(1:nOrb(iSymR),1:nOrb(iSymS)))
          KM(iOff(iSymR)+1:iOff(iSymR)+nOrb(iSymR),iOff(iSymS)+1:iOff(iSymS)+nOrb(iSymS),kg,lg) = &
            Blk(1:nOrb(iSymR),1:nOrb(iSymS))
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
    nO = nOrb(iSym)
    if (nO > 0) then
      call mma_allocate(Sq,nB,nB,Label='Sq')
      call mma_allocate(Tmp,nB,nO,Label='Tmp')
      call Square(HAO(iOffT+1),Sq,1,nB,nB)
      iC = iOffC+nFro(iSym)*nB+1
      call DGEMM_('N','N',nB,nO,nB,One,Sq,nB,CMO(iC),nB,Zero,Tmp,nB)
      call DGEMM_('T','N',nO,nO,nB,One,CMO(iC),nB,Tmp,nB,Zero,H(iOff(iSym)+1,iOff(iSym)+1),nOrbT)
      call mma_deallocate(Sq)
      call mma_deallocate(Tmp)
    end if
    iOffT = iOffT+nTri_Elem(nB)
    iOffC = iOffC+nB**2
  end do
  call mma_deallocate(HAO)

  ! FI = h + sum_i (2 J^ii - K^ii), FA = sum_tu D_tu (J^tu - K^tu/2)
  FI(:,:) = H(:,:)
  FA(:,:) = Zero
  do kg=1,nOcc
    i = Occ(kg)
    if (Typ(i) == 1) FI(:,:) = FI(:,:)+Two*JM(:,:,kg,kg)-KM(:,:,kg,kg)
  end do
  do t=1,nAct
    do u=1,nAct
      FA(:,:) = FA(:,:)+Dact(t,u)*(JM(:,:,OccOf(Act(t)),OccOf(Act(u)))-Half*KM(:,:,OccOf(Act(t)),OccOf(Act(u))))
    end do
  end do

  ! A matrix
  AM(:,:) = Zero
  do kg=1,nOcc
    i = Occ(kg)
    if (Typ(i) == 1) AM(:,i) = Two*(FI(:,i)+FA(:,i))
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
    if (Typ(i) == 1) E_Cur = E_Cur+H(i,i)+FI(i,i)
  end do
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
end subroutine SO_Orbitals

function SO_Energy() result(E)
  real(kind=wp) :: E
  E = E_Cur
end function SO_Energy

!> g_pq = dE/dR_pq (p > q) at R = 0, stored antisymmetric: g = 2 (A - A^T)
subroutine SO_Gradient(G)
  real(kind=wp), intent(out) :: G(nOrbT,nOrbT)
  G(:,:) = 2.0_wp*(AM(:,:)-transpose(AM(:,:)))
end subroutine SO_Gradient

!> HR = Hessian times the rotation R (antisymmetric), as an antisymmetric
!> matrix: Y = A R^T + R^T A + 2 sum_ls G^ql_ps R_sl,  HR = Y - Y^T
subroutine SO_HessVec(R,HR)
  use Constants, only: Zero, One, Two, Four
  real(kind=wp), intent(in) :: R(nOrbT,nOrbT)
  real(kind=wp), intent(out) :: HR(nOrbT,nOrbT)
  real(kind=wp), allocatable :: Y(:,:), F(:,:), Lm(:,:)
  integer(kind=iwp) :: q, l, qg, lg, t, u, v, w, vg
  real(kind=wp) :: Fac

  allocate(Y(nOrbT,nOrbT),F(nOrbT,nOrbT),Lm(nOrbT,nOrbT))
  F(:,:) = FI(:,:)+FA(:,:)
  call DGEMM_('N','T',nOrbT,nOrbT,nOrbT,One,AM,nOrbT,R,nOrbT,Zero,Y,nOrbT)
  call DGEMM_('T','N',nOrbT,nOrbT,nOrbT,One,R,nOrbT,AM,nOrbT,One,Y,nOrbT)
  do qg=1,nOcc
    q = Occ(qg)
    do lg=1,nOcc
      l = Occ(lg)
      ! G^ql (p,s) contracted: Y(p,q) += 2 sum_s G^ql_ps R_sl
      if ((Typ(q) == 1) .and. (Typ(l) == 1)) then
        ! G^ij = 2 [F delta_ij + L^ij],  L^ij_ps = 4 K^ij_ps - K^ij_sp - J^ij_ps
        Lm(:,:) = Four*KM(:,:,qg,lg)-transpose(KM(:,:,qg,lg))-JM(:,:,qg,lg)
        if (q == l) Lm(:,:) = Lm(:,:)+F(:,:)
        call DGEMV_('N',nOrbT,nOrbT,Four,Lm,nOrbT,R(:,l),1,One,Y(:,q),1)
      else if ((Typ(q) == 2) .and. (Typ(l) == 1)) then
        ! G^tj_ps = sum_v D_tv L^vj_ps
        t = ActOf(q)
        Lm(:,:) = Zero
        do v=1,nAct
          vg = OccOf(Act(v))
          Lm(:,:) = Lm(:,:)+Dact(t,v)*(Four*KM(:,:,vg,lg)-transpose(KM(:,:,vg,lg))-JM(:,:,vg,lg))
        end do
        call DGEMV_('N',nOrbT,nOrbT,Two,Lm,nOrbT,R(:,l),1,One,Y(:,q),1)
      else if ((Typ(q) == 1) .and. (Typ(l) == 2)) then
        ! G^jt_ps = G^tj_sp
        t = ActOf(l)
        Lm(:,:) = Zero
        do v=1,nAct
          vg = OccOf(Act(v))
          Lm(:,:) = Lm(:,:)+Dact(t,v)*(Four*KM(:,:,vg,qg)-transpose(KM(:,:,vg,qg))-JM(:,:,vg,qg))
        end do
        call DGEMV_('T',nOrbT,nOrbT,Two,Lm,nOrbT,R(:,l),1,One,Y(:,q),1)
      else
        ! G^tu_ps = FI_ps D_tu + sum_vw [J^vw_ps G_tu,vw + 2 K^vw_ps G_tv,uw]
        t = ActOf(q)
        u = ActOf(l)
        Lm(:,:) = FI(:,:)*Dact(t,u)
        do v=1,nAct
          do w=1,nAct
            Fac = Gam(t,u,v,w)
            if (Fac /= Zero) Lm(:,:) = Lm(:,:)+Fac*JM(:,:,OccOf(Act(v)),OccOf(Act(w)))
            Fac = Gam(t,v,u,w)
            if (Fac /= Zero) Lm(:,:) = Lm(:,:)+Two*Fac*KM(:,:,OccOf(Act(v)),OccOf(Act(w)))
          end do
        end do
        call DGEMV_('N',nOrbT,nOrbT,Two,Lm,nOrbT,R(:,l),1,One,Y(:,q),1)
      end if
    end do
  end do
  HR(:,:) = Y(:,:)-transpose(Y(:,:))
  deallocate(Y,F,Lm)
end subroutine SO_HessVec

subroutine SO_Dense_Free()
  if (allocated(Occ)) deallocate(Occ,Act,OccOf,ActOf,SymOf,Typ)
  if (allocated(Dact)) deallocate(Dact,Gam)
  if (allocated(JM)) deallocate(JM,KM,H,FI,FA,AM)
  nOrbT = 0
  nOcc = 0
  nAct = 0
end subroutine SO_Dense_Free

end module SO_Dense
