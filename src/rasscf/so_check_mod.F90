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
!  SO_Check
!
!> @brief
!>   Development checks of the second-order optimizer quantities
!>   (environment variable MOLCAS_SO_CHECK=YES).
!>
!> @details
!> Check 1: the active Fock matrix rebuilt from the integrals of
!> SO_Integrals,
!>   FA_rs = sum_tu D_tu [ (rs|tu) - 1/2 (rt|su) ],
!> against the FA matrix of RASSCF (transformed from the AO basis).

module SO_Check_Mod

use rasscf_global, only: ExFac, l_casdft, lRoots, NACPAR, NACPR2
use Fock_util_global, only: DoCholesky
use RAS_Solver, only: Problem, Solver_CI_Length, Solver_CI_Sigma, Solver_CI_Transition_RDMs, Solver_Get_CI
use CI_Input, only: NACTEL
use SO_Integrals, only: nOrbSO, SO_Get_J, SO_Get_K, SO_Integrals_Free, SO_Transform
use SO_Dense, only: nAct, nOrbT, SO_Build_Eff, SO_Dens_Diff, SO_Dense_Free, SO_Dense_Setup, SO_E2_Integrals, SO_E2_Orbital, &
                    SO_Energy, SO_Energy_Dens, SO_Exp_Matrix, SO_Exp_Rotate, SO_First_Order_H, SO_Gradient, SO_Gradient_Dens, &
                    SO_HessVec, SO_HessVec_Fock, SO_Is_Rotation, SO_Orbitals, SO_Pack_H2, SO_Sq_Densities, SO_Unblock_D, Typ, &
                    Typ_Act
use Orbital_Spaces, only: nAsh, nBas, nFro, nIsh, nSym, nTot1, nTot2
use Index_Functions, only: iTri, nTri_Elem
use BLAS_wrappers, only: dgemm_
use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Zero, One, Two, Three, Four, Half
use Definitions, only: wp, iwp, u6

implicit none
private

public :: SO_Check, SO_Check_Requested, SO_CI_Check, SO_Coupled_Check, SO_E2_Check, SO_FD_Check

contains

!> Check of the solver's CI operations (AS_Solver ci_*), after the CI step of
!> the first iteration, with the integrals of the problem (h1, g2 as given to
!> the solver; RASSCF's h1 carries the core energy on its diagonal, so c.(H c)
!> is the total energy). Independent of the density layouts, for every root c
!> and one transition pair:
!>   1. E(sigma) = c.(H c)/c.c against the solver's energy, and |H c - E c|;
!>   2. E(dens) = sum_tu h_tu D_tu + 1/2 sum_tuvx g_tuvx P_tuvx from
!>      ci_transition_rdms(c,c) against c.(H c), and tr D = N_act <c|c>;
!>   3. the same with L = root 1 and R = a fixed pseudo-random vector (L /= R):
!>      <L|H|R> from the transition densities against L.(H R).
!> The densities are square (D(t,u), P(tu,vx) packed over tu >= vx, tu = t+(u-1)*nAct);
!> h1(iTri(t,u)) and g2(iTri(iTri(t,u),iTri(v,x))) as in Problem.
subroutine SO_CI_Check(Energy)
  real(kind=wp), intent(in) :: Energy(:)
  integer(kind=iwp) :: i, iSt, n, nA
  real(kind=wp) :: cc, Ed, EH, Res, Tr
  real(kind=wp), allocatable :: c(:), D(:), P(:), R(:), s(:)

  write(u6,'(/,1X,A)') 'SO_CI_Check: CI operations of the solver'
  n = Solver_CI_Length()
  if (n == 0) then
    write(u6,'(1X,A)') 'SO_CI_Check: the solver gives no access to its CI vectors (skipped)'
    return
  end if
  nA = Problem%nOrb
  call mma_allocate(c,n,Label='CIChk_c')
  call mma_allocate(s,n,Label='CIChk_s')
  call mma_allocate(R,n,Label='CIChk_R')
  call mma_allocate(D,nA**2,Label='CIChk_D')
  call mma_allocate(P,nTri_Elem(nA**2),Label='CIChk_P')
  do iSt=1,size(Energy,kind=iwp)
    if (.not. Solver_Get_CI(iSt,c)) then
      write(u6,'(1X,A,I3)') 'SO_CI_Check: no CI vector for root',iSt
      cycle
    end if
    if (.not. Solver_CI_Sigma(Problem%h1,Problem%g2,c,s)) cycle
    cc = dot_product(c,c)
    EH = dot_product(c,s)
    Res = sqrt(sum((s-(EH/cc)*c)**2)/cc)
    if (.not. Solver_CI_Transition_RDMs(c,c,D,P)) cycle
    Ed = E_Dens(D,P)
    Tr = Trace(D)
    write(u6,'(1X,A,I3,A,F18.10,A,ES10.2,A,ES10.2)') 'SO_CI_Check: root',iSt,' E(sigma) =',EH/cc, &
                                                     '  E(sigma)-E(solver) =',EH/cc-Energy(iSt),'  |Hc-Ec| =',Res
    write(u6,'(1X,A,ES10.2,A,ES10.2)') 'SO_CI_Check:          E(dens)-c.Hc =',Ed-EH,'  tr D - N <c|c> =',Tr-NACTEL*cc
  end do
  ! transition pair: L = root 1, R = fixed pseudo-random vector
  if (Solver_Get_CI(1,c)) then
    do i=1,n
      R(i) = sin(real(7*i+3,kind=wp))
    end do
    if (Solver_CI_Sigma(Problem%h1,Problem%g2,R,s) .and. Solver_CI_Transition_RDMs(c,R,D,P)) then
      Ed = E_Dens(D,P)
      EH = dot_product(c,s)
      write(u6,'(1X,A,ES10.2,A,ES10.2,A,ES10.2)') 'SO_CI_Check: L/=R  <L|H|R>(dens) - L.(HR) =',Ed-EH,'  (L.(HR) =',EH, &
                                                  ')  tr D - N <L|R> =',Trace(D)-NACTEL*dot_product(c,R)
    end if
  end if
  call mma_deallocate(c)
  call mma_deallocate(s)
  call mma_deallocate(R)
  call mma_deallocate(D)
  call mma_deallocate(P)

  contains

  function E_Dens(D1,P2) result(E)
    real(kind=wp), intent(in) :: D1(:), P2(:)
    real(kind=wp) :: E
    integer(kind=iwp) :: t, tu, u, v, vx, x
    E = Zero
    do u=1,nA
      do t=1,nA
        E = E+Problem%h1(iTri(t,u))*D1(t+(u-1)*nA)
      end do
    end do
    do x=1,nA
      do v=1,nA
        vx = v+(x-1)*nA
        do u=1,nA
          do t=1,nA
            tu = t+(u-1)*nA
            E = E+Half*Problem%g2(iTri(iTri(t,u),iTri(v,x)))*P2(iTri(tu,vx))
          end do
        end do
      end do
    end do
  end function E_Dens

  function Trace(D1) result(Tr1)
    real(kind=wp), intent(in) :: D1(:)
    real(kind=wp) :: Tr1
    integer(kind=iwp) :: t
    Tr1 = Zero
    do t=1,nA
      Tr1 = Tr1+D1(t+(t-1)*nA)
    end do
  end function Trace

end subroutine SO_CI_Check

!> Environment variable MOLCAS_SO_CHECK, development only (not in the
!> manual): a value starting with Y or y switches on the checks of this
!> module (finite differences, active Fock matrix, AH Davidson against the
!> dense solver), printed to the output; unset or any other value: off.
function SO_Check_Requested() result(Res)
  logical(kind=iwp) :: Res
  integer(kind=iwp) :: iStat, Length
  character(len=8) :: Val
  call get_environment_variable('MOLCAS_SO_CHECK',Val,Length,iStat)
  Res = (iStat == 0) .and. ((Val(1:1) == 'Y') .or. (Val(1:1) == 'y'))
end function SO_Check_Requested

!> CMO: orbitals; D: active 1-RDM (RASSCF's DMAT after the CI step, symmetry-blocked);
!> FA: active Fock matrix of RASSCF (AO, triangular per irrep, as after TRACTL2)
subroutine SO_Check(CMO,D,FA,TUVX)
  real(kind=wp), intent(in) :: CMO(nTot2), D(NACPAR), FA(nTot1), TUVX(NACPR2)
  integer(kind=iwp) :: iOffA(8), iOffC, iOffF, iSym, jSym, MaxOrb, nB, nO, r, s, t, tg, u, ug
  real(kind=wp) :: Diff, DMax, Dtu
  real(kind=wp), allocatable :: Dg(:), FAO(:,:), FChk(:,:), FOff(:,:), J(:,:), K(:,:), Tmp(:,:)

  write(u6,'(/,1X,A)') 'SO_Check: integrals of the second-order optimizer'
  call mma_allocate(Dg,max(1,nTri_Elem(sum(nAsh(1:nSym)))),Label='Dg')
  call SO_Unblock_D(D,Dg)
  call SO_Transform(CMO)

  iOffA(1) = 0
  do iSym=2,nSym
    iOffA(iSym) = iOffA(iSym-1)+nAsh(iSym-1)
  end do
  MaxOrb = max(1,maxval(nOrbSO(1:nSym)))
  call mma_allocate(FChk,MaxOrb,MaxOrb,Label='FChk')
  call mma_allocate(FOff,MaxOrb,MaxOrb,Label='FOff')

  DMax = Zero
  iOffF = 0
  iOffC = 0
  do iSym=1,nSym
    FChk(:,:) = Zero
    FOff(:,:) = Zero
    ! J, K of this irrep, contiguous: SO_Get_J/K take them as explicit-shape
    call mma_allocate(J,nOrbSO(iSym),nOrbSO(iSym),Label='J')
    call mma_allocate(K,nOrbSO(iSym),nOrbSO(iSym),Label='K')
    do jSym=1,nSym
      do t=1,nAsh(jSym)
        tg = iOffA(jSym)+t
        do u=1,nAsh(jSym)
          ug = iOffA(jSym)+u
          Dtu = Dg(iTri(tg,ug))
          if (Dtu == Zero) cycle
          call SO_Get_J(iSym,iSym,jSym,jSym,nFro(jSym)+nIsh(jSym)+t,nFro(jSym)+nIsh(jSym)+u,J)
          call SO_Get_K(iSym,iSym,jSym,jSym,nFro(jSym)+nIsh(jSym)+t,nFro(jSym)+nIsh(jSym)+u,K)
          if (t == u) then
            FChk(1:nOrbSO(iSym),1:nOrbSO(iSym)) = FChk(1:nOrbSO(iSym),1:nOrbSO(iSym))+ &
                                                  Dtu*(J(:,:)-Half*K(:,:))
          else
            FOff(1:nOrbSO(iSym),1:nOrbSO(iSym)) = FOff(1:nOrbSO(iSym),1:nOrbSO(iSym))+ &
                                                  Dtu*(J(:,:)-Half*K(:,:))
          end if
        end do
      end do
    end do
    call mma_deallocate(J)
    call mma_deallocate(K)
    FChk(:,:) = FChk(:,:)+FOff(:,:)
    ! FA of RASSCF (after TRACTL2) is in the AO basis: FA(MO) = C^T FA(AO) C
    nB = nBas(iSym)
    nO = nOrbSO(iSym)
    if (nO > 0) then
      call mma_allocate(FAO,nB,nB,Label='FAO')
      call mma_allocate(Tmp,nB,nO,Label='Tmp')
      call Square(FA(iOffF+1),FAO,1,nB,nB)
      call DGEMM_('N','N',nB,nO,nB,One,FAO,nB,CMO(iOffC+1),nB,Zero,Tmp,nB)
      call DGEMM_('T','N',nO,nO,nB,One,CMO(iOffC+1),nB,Tmp,nB,Zero,FOff,MaxOrb)
      do r=1,nO
        do s=1,r
          Diff = abs(FChk(r,s)-FOff(r,s))
          DMax = max(DMax,Diff)
        end do
      end do
      call mma_deallocate(FAO)
      call mma_deallocate(Tmp)
    end if
    iOffF = iOffF+nTri_Elem(nB)
    iOffC = iOffC+nB**2
  end do
  write(u6,'(1X,A,ES12.3)') 'SO_Check: max |FA(integrals) - FA(RASSCF)| =',DMax

  ! Check 0 (C1 only): permutation symmetry of the integrals read back,
  ! (rs|kl) = (kl|rs) and (rk|sl) [EXCH] = (rk|sl) [COUL], all occupied
  if (nSym == 1) call Check_Integral_Symmetry()

  call mma_deallocate(FChk)
  call mma_deallocate(FOff)
  call mma_deallocate(Dg)
  call SO_Integrals_Free()

  contains

  !> Check 0 (C1 only): permutation symmetry of the integrals read back
  subroutine Check_Integral_Symmetry()
    integer(kind=iwp) :: kk, ll, nO, r, s
    real(kind=wp) :: DJ, DK
    real(kind=wp), allocatable :: JAll(:,:,:,:), KAll(:,:,:,:)
    nO = nFro(1)+nIsh(1)+nAsh(1)
    call mma_allocate(J,nOrbSO(1),nOrbSO(1),Label='J')
    call mma_allocate(K,nOrbSO(1),nOrbSO(1),Label='K')
    call mma_allocate(JAll,nO,nO,nO,nO,Label='JAll')
    call mma_allocate(KAll,nO,nO,nO,nO,Label='KAll')
    do kk=1,nO
      do ll=1,nO
        call SO_Get_J(1,1,1,1,kk,ll,J)
        call SO_Get_K(1,1,1,1,kk,ll,K)
        JAll(:,:,kk,ll) = J(1:nO,1:nO)
        KAll(:,:,kk,ll) = K(1:nO,1:nO)
      end do
    end do
    DJ = Zero
    DK = Zero
    do kk=1,nO
      do ll=1,nO
        do r=1,nO
          do s=1,nO
            DJ = max(DJ,abs(JAll(r,s,kk,ll)-JAll(kk,ll,r,s)))
            DK = max(DK,abs(KAll(r,s,kk,ll)-JAll(r,kk,s,ll)))
          end do
        end do
      end do
    end do
    write(u6,'(1X,A,2ES12.3)') 'SO_Check: max |(rs|kl)-(kl|rs)|, max |K-J| =',DJ,DK
    DJ = Zero
    do kk=1,nAsh(1)
      do ll=1,nAsh(1)
        do r=1,nAsh(1)
          do s=1,nAsh(1)
            DJ = max(DJ,abs(JAll(nFro(1)+nIsh(1)+r,nFro(1)+nIsh(1)+s,nFro(1)+nIsh(1)+kk,nFro(1)+nIsh(1)+ll)- &
                            TUVX(iTri(iTri(r,s),iTri(kk,ll)))))
          end do
        end do
      end do
    end do
    write(u6,'(1X,A,ES12.3,2F14.8)') 'SO_Check: max |(tu|vx) - TUVX|, (11|11) both:',DJ, &
                                     JAll(nFro(1)+nIsh(1)+1,nFro(1)+nIsh(1)+1,nFro(1)+nIsh(1)+1,nFro(1)+nIsh(1)+1),TUVX(1)
    write(u6,'(1X,A,4F14.8)') 'SO_Check: (11|11) (22|11) (12|12) (21|21):',JAll(1,1,1,1),JAll(2,2,1,1),KAll(1,1,2,2), &
                              JAll(1,2,1,2)
    call mma_deallocate(J)
    call mma_deallocate(K)
    call mma_deallocate(JAll)
    call mma_deallocate(KAll)
  end subroutine Check_Integral_Symmetry

end subroutine SO_Check

!> Check 2: gradient and Hessian of the energy for fixed densities
!> (SO_Dense) against central finite differences along random
!> directions of non-redundant rotations (inactive-active,
!> inactive-secondary, active-secondary).
subroutine SO_FD_Check(CMO,D,P)
  real(kind=wp), intent(in) :: CMO(nTot2), D(NACPAR), P(NACPR2)
  integer(kind=iwp) :: iTry, p_, q_
  real(kind=wp) :: E0, Em, Ep, Eps, gFD, gv, hFD, Seed, vHv
  real(kind=wp), allocatable :: CRot(:), G(:,:), HR(:,:), R(:,:)

  write(u6,'(/,1X,A)') 'SO_FD_Check: energy expansion for fixed densities vs finite differences'
  call SO_Dense_Setup(D,P)
  call SO_Orbitals(CMO)
  E0 = SO_Energy()
  write(u6,'(1X,A,F20.12)') 'SO_FD_Check: E(fixed densities) =',E0
  call mma_allocate(G,nOrbT,nOrbT,Label='G')
  call mma_allocate(HR,nOrbT,nOrbT,Label='HR')
  call mma_allocate(R,nOrbT,nOrbT,Label='R')
  call mma_allocate(CRot,nTot2,Label='CRot')
  call SO_Gradient(G)
  Seed = 0.3_wp
  Eps = 1.0e-3_wp
  do iTry=1,3
    call Random_Rotation(Seed,One,R)
    ! analytic: g.v and v.H.v over the independent parameters (p > q)
    call SO_Orbitals(CMO)
    call SO_HessVec(R,HR)
    gv = Zero
    vHv = Zero
    do p_=1,nOrbT
      do q_=1,p_-1
        gv = gv+R(p_,q_)*G(p_,q_)
        vHv = vHv+R(p_,q_)*HR(p_,q_)
      end do
    end do
    call SO_Exp_Rotate(CMO,nOrbT,R,Eps,CRot)
    call SO_Orbitals(CRot)
    Ep = SO_Energy()
    call SO_Exp_Rotate(CMO,nOrbT,R,-Eps,CRot)
    call SO_Orbitals(CRot)
    Em = SO_Energy()
    gFD = (Ep-Em)/(Two*Eps)
    hFD = (Ep+Em-Two*E0)/Eps**2
    ! Richardson extrapolation of the gradient (step Eps/2)
    call SO_Exp_Rotate(CMO,nOrbT,R,Half*Eps,CRot)
    call SO_Orbitals(CRot)
    Ep = SO_Energy()
    call SO_Exp_Rotate(CMO,nOrbT,R,-Half*Eps,CRot)
    call SO_Orbitals(CRot)
    Em = SO_Energy()
    gFD = (Four*(Ep-Em)/Eps-gFD)/Three
    write(u6,'(1X,A,I2,2(A,2ES16.8))') 'SO_FD_Check: try',iTry,'  g.v anal/FD',gv,gFD,'  v.H.v anal/FD',vHv,hFD
  end do
  call mma_deallocate(G)
  call mma_deallocate(HR)
  call mma_deallocate(R)
  call mma_deallocate(CRot)
  call SO_Dense_Free()

end subroutine SO_FD_Check

!> Check 4 (one-step optimizer): the coupled orbital-CI expansion of SO_OneStep
!> for the (state-averaged) energy E(R,c) = sum_I w_I <c_I|H(R)|c_I>/<c_I|c_I>.
!> The expansion point is NOT the converged one: the orbitals are CMO exp(R0)
!> for a fixed pseudo-random R0, with the CI vectors of CMO, so the CI
!> gradient is not zero (the normal state of a one-step iteration):
!>   a. sum_I w_I ci_transition_rdms(c_I,c_I) (SO_Sq_Densities) against DMAT/PMAT,
!>      the gradient from them against SO_Gradient, the energy from them
!>      against sum_I w_I c_I.(H c_I) (H: SO_Pack_H2 at T = 0);
!>   b. H~(R) of SO_First_Order_H against (SO_Pack_H2(R) - SO_Pack_H2(-R))/2
!>      (exact first order, H2 is quadratic in T);
!>   c. for random x = (R, dc) (dc projected): the gradient g.x and x.(H x)
!>      against central differences of E(eps) = E(orbitals exp(eps R),
!>      normalized c_I + eps dc_I) (Richardson-extrapolated); and
!>      x.(H y) = y.(H x) for a second random y.
!> The orbital parts are dotted over the non-redundant pairs p > q.
subroutine SO_Coupled_Check(CMO,D,P,FI)
  use SO_OneStep, only: Cv, ESt, nCI, OS_CI_Gradient, OS_Free, OS_HessVec, OS_Project, OS_Setup, OS_Supported, Wt
  real(kind=wp), intent(in) :: CMO(nTot2), D(NACPAR), P(NACPR2), FI(nTot1)
  integer(kind=iwp) :: i, jS, p_, q_
  real(kind=wp) :: d1, d2, dEc, Diff, E0, E1, E2, Ec, Em, Ep, Eps, ERef, gx, h1Eps, h2Eps, Seed, xHx, xHy, yHx
  logical(kind=iwp) :: Ok, Orth
  character(len=80) :: Why
  real(kind=wp), allocatable :: CMOx(:), CRot(:), cs(:), Cs_Prev(:,:), dc1(:,:), dc2(:,:), Dm(:,:), DmS(:,:), Dsq(:), G(:,:), &
                                G0(:,:), g20(:), g2m(:), g2p(:), g2t(:), gc(:,:), Gm(:,:,:,:), GmS(:,:,:,:), h10(:), h1m(:), &
                                h1p(:), h1t(:), Hdc1(:,:), Hdc2(:,:), HR1(:,:), HR2(:,:), Psq(:), R0(:,:), R1(:,:), R2(:,:)
  logical(kind=iwp), allocatable :: IsA(:,:)

  write(u6,'(/,1X,A)') 'SO_Coupled_Check: orbital-CI coupling of the one-step optimizer'
  if ((ExFac /= One) .and. (.not. l_casdft)) then
    write(u6,'(1X,A)') 'SO_Coupled_Check: modified 2-RDM (ExFac) (skipped)'
    return
  end if
  Ok = OS_Supported(Why)
  if (.not. Ok) write(u6,'(1X,2A)') 'SO_Coupled_Check: one-step version 1 would not apply: ',trim(Why)
  if (Solver_CI_Length() == 0) return

  call SO_Dense_Setup(D,P)
  call mma_allocate(CMOx,nTot2,Label='CpChk_CMOx')
  call mma_allocate(CRot,nTot2,Label='CpChk_CRot')
  call mma_allocate(R0,nOrbT,nOrbT,Label='CpChk_R0')
  call mma_allocate(R1,nOrbT,nOrbT,Label='CpChk_R1')
  call mma_allocate(R2,nOrbT,nOrbT,Label='CpChk_R2')
  call mma_allocate(HR1,nOrbT,nOrbT,Label='CpChk_HR1')
  call mma_allocate(HR2,nOrbT,nOrbT,Label='CpChk_HR2')
  call mma_allocate(G,nOrbT,nOrbT,Label='CpChk_G')
  call mma_allocate(G0,nOrbT,nOrbT,Label='CpChk_G0')
  call mma_allocate(h10,nTri_Elem(nAct),Label='CpChk_h10')
  call mma_allocate(h1p,nTri_Elem(nAct),Label='CpChk_h1p')
  call mma_allocate(h1m,nTri_Elem(nAct),Label='CpChk_h1m')
  call mma_allocate(h1t,nTri_Elem(nAct),Label='CpChk_h1t')
  call mma_allocate(g20,nTri_Elem(nTri_Elem(nAct)),Label='CpChk_g20')
  call mma_allocate(g2p,nTri_Elem(nTri_Elem(nAct)),Label='CpChk_g2p')
  call mma_allocate(g2m,nTri_Elem(nTri_Elem(nAct)),Label='CpChk_g2m')
  call mma_allocate(g2t,nTri_Elem(nTri_Elem(nAct)),Label='CpChk_g2t')
  call mma_allocate(Dsq,nAct**2,Label='CpChk_Dsq')
  call mma_allocate(Psq,nTri_Elem(nAct**2),Label='CpChk_Psq')
  call mma_allocate(Dm,nAct,nAct,Label='CpChk_Dm')
  call mma_allocate(Gm,nAct,nAct,nAct,nAct,Label='CpChk_Gm')
  call mma_allocate(DmS,nAct,nAct,Label='CpChk_DmS')
  call mma_allocate(GmS,nAct,nAct,nAct,nAct,Label='CpChk_GmS')

  ! expansion point: orbitals CMO exp(R0), Hamiltonian there, CI vectors of CMO
  Seed = 0.61_wp
  call Random_Rotation(Seed,0.1_wp,R0)
  call SO_Exp_Rotate(CMO,nOrbT,R0,One,CMOx)
  call SO_Orbitals(CMOx)
  R1(:,:) = Zero
  call SO_Pack_H2(R1,NACTEL,h10,g20,Ec)
  call OS_Setup(h10,g20,Ok)
  if (.not. Ok) then
    write(u6,'(1X,A)') 'SO_Coupled_Check: no CI vectors or sigma vectors (skipped)'
  else
    call mma_allocate(cs,nCI,Label='CpChk_cs')
    call mma_allocate(dc1,nCI,lRoots,Label='CpChk_dc1')
    call mma_allocate(dc2,nCI,lRoots,Label='CpChk_dc2')
    call mma_allocate(Hdc1,nCI,lRoots,Label='CpChk_Hdc1')
    call mma_allocate(Hdc2,nCI,lRoots,Label='CpChk_Hdc2')
    call mma_allocate(gc,nCI,lRoots,Label='CpChk_gc')
    call mma_allocate(Cs_Prev,nCI,lRoots,Label='CpChk_CsP')
    call mma_allocate(IsA,nOrbT,nOrbT,Label='CpChk_IsA')
    Orth = .false.

    ! a. densities, gradient, energy
    call Weighted_Densities(Zero)
    call SO_Gradient(G0)
    call SO_Gradient_Dens(DmS,GmS,One,G)
    ERef = sum(Wt(:)*ESt(:))
    write(u6,'(1X,A,I3,A,ES10.2,A,ES10.2,A,ES10.2)') 'SO_Coupled_Check:',lRoots,' state(s); max |densities - DMAT,PMAT| =', &
                                                     SO_Dens_Diff(DmS,GmS),'  |gradient diff| =',maxval(abs(G(:,:)-G0(:,:))), &
                                                     '  E(dens) - sum w c.Hc =',SO_Energy_Dens(DmS,GmS)-ERef
    call OS_CI_Gradient(gc)
    write(u6,'(1X,A,ES10.2,A,ES10.2)') 'SO_Coupled_Check: at the expansion point max |g_orb| =',maxval(abs(G0(:,:))), &
                                       '  max |g_CI| =',maxval(abs(gc(:,:)))
    ! the projector OS_Project needs orthonormal averaged states
    Diff = Zero
    do jS=1,lRoots
      if (Wt(jS) == Zero) cycle
      do i=1,lRoots
        if (Wt(i) == Zero) cycle
        Diff = max(Diff,abs(dot_product(Cv(:,jS),Cv(:,i))-merge(One,Zero,i == jS)))
      end do
    end do
    write(u6,'(1X,A,ES10.2)') 'SO_Coupled_Check: averaged states, max |<c_I|c_J> - delta_IJ| =',Diff

    ! b. first-order Hamiltonian, direct against the second-order one
    call Random_Rotation(Seed,One,R1)
    call SO_First_Order_H(R1,NACTEL,h1t,g2t,dEc)
    call SO_Pack_H2(R1,NACTEL,h1p,g2p,Ep)
    R2(:,:) = -R1(:,:)
    call SO_Pack_H2(R2,NACTEL,h1m,g2m,Em)
    Diff = max(maxval(abs(h1t(:)-Half*(h1p(:)-h1m(:)))),maxval(abs(g2t(:)-Half*(g2p(:)-g2m(:)))))
    write(u6,'(1X,A,ES10.2,A,ES10.2,A,ES10.2)') 'SO_Coupled_Check: max |H~(direct) - H~(from H2)| =',Diff,'  dEc diff =', &
                                                dEc-Half*(Ep-Em),'  (max |h~| =',maxval(abs(h1t(:)))

    ! c. gradient and Hessian against the energy; symmetry (exact H_oo)
    call FD_Part('exact H_oo',.false.)
    ! c'. the same without the Rayleigh-Ritz of OS_Setup (mutation): the
    ! energy of the orthonormalized states then misses the second-order term
    if (count(Wt(:) /= Zero,kind=iwp) > 1) then
      ! (the finite differences left SO_Dense at a displaced point)
      call SO_Orbitals(CMOx)
      call OS_Setup(h10,g20,Ok,No_RR=.true.)
      call OS_CI_Gradient(gc)
      call FD_Part('no RR (mutation)',.false.)
    end if

    ! d. compact mode (the production path, SO_Orbitals with FI): H_oo =
    ! SO_HessVec_Mixed, exact for the rotations with an active orbital, so x
    ! and y are restricted to those; expansion point = the orbitals of this
    ! iteration (CI converged for them)
    CMOx(:) = CMO(:)
    call SO_Orbitals(CMOx)
    R1(:,:) = Zero
    call SO_Pack_H2(R1,NACTEL,h10,g20,Ec)
    call SO_Gradient(G)
    call SO_Orbitals(CMOx,FI)
    call SO_Build_Eff()
    call OS_Setup(h10,g20,Ok)
    call Weighted_Densities(Zero)
    call SO_Gradient(G0)
    call OS_CI_Gradient(gc)
    write(u6,'(1X,A,ES10.2,A,ES10.2)') 'SO_Coupled_Check: compact mode, max |g_orb(compact) - g_orb(all pairs)| =', &
                                       maxval(abs(G0(:,:)-G(:,:))),'  max |g_CI| =',maxval(abs(gc(:,:)))
    do q_=1,nOrbT
      do p_=1,nOrbT
        IsA(p_,q_) = (p_ /= q_) .and. SO_Is_Rotation(max(p_,q_),min(p_,q_)) .and. &
                     ((Typ(p_) == Typ_Act) .or. (Typ(q_) == Typ_Act))
      end do
    end do
    call FD_Part('compact, mixed H_oo, active rotations',.true.)

    ! e. compact mode with the Fock builds (SO_HessVec_Fock, the one-step H_oo): the exact
    ! H_oo for all rotations, against SO_HessVec with the integrals of all occupied pairs,
    ! without and with the LK screening of production (Cholesky/RI only: the LK backend)
    if (DoCholesky) then
      call Random_Rotation(Seed,One,R1)
      call SO_Orbitals(CMOx)
      call SO_HessVec(R1,HR1)
      call SO_Orbitals(CMOx,FI)
      call SO_HessVec_Fock(R1,HR2,Screen=.false.)
      d1 = Rot_Max_Diff()
      call SO_HessVec_Fock(R1,HR2)
      d2 = Rot_Max_Diff()
      write(u6,'(1X,A,ES10.2,A,ES10.2,A,ES10.2)') 'SO_Coupled_Check: H_oo Fock builds vs all pairs, max|HR| =',Rot_Max(HR1), &
                                                  '  diff unscreened =',d1,'  screened =',d2
    end if

    call mma_deallocate(cs)
    call mma_deallocate(dc1)
    call mma_deallocate(dc2)
    call mma_deallocate(Hdc1)
    call mma_deallocate(Hdc2)
    call mma_deallocate(gc)
    call mma_deallocate(Cs_Prev)
    call mma_deallocate(IsA)
  end if
  call OS_Free()
  call mma_deallocate(CMOx)
  call mma_deallocate(CRot)
  call mma_deallocate(R0)
  call mma_deallocate(R1)
  call mma_deallocate(R2)
  call mma_deallocate(HR1)
  call mma_deallocate(HR2)
  call mma_deallocate(G)
  call mma_deallocate(G0)
  call mma_deallocate(h10)
  call mma_deallocate(h1p)
  call mma_deallocate(h1m)
  call mma_deallocate(h1t)
  call mma_deallocate(g20)
  call mma_deallocate(g2p)
  call mma_deallocate(g2m)
  call mma_deallocate(g2t)
  call mma_deallocate(Dsq)
  call mma_deallocate(Psq)
  call mma_deallocate(Dm)
  call mma_deallocate(Gm)
  call mma_deallocate(DmS)
  call mma_deallocate(GmS)
  call SO_Dense_Free()

  contains

  !> max |HR2 - HR1| over the non-redundant rotations
  function Rot_Max_Diff() result(Dmax)
    real(kind=wp) :: Dmax
    integer(kind=iwp) :: ip, iq
    Dmax = Zero
    do iq=1,nOrbT
      do ip=iq+1,nOrbT
        if (SO_Is_Rotation(ip,iq)) Dmax = max(Dmax,abs(HR2(ip,iq)-HR1(ip,iq)))
      end do
    end do
  end function Rot_Max_Diff

  !> max |HR| over the non-redundant rotations
  function Rot_Max(HR) result(Hmax)
    real(kind=wp), intent(in) :: HR(nOrbT,nOrbT)
    real(kind=wp) :: Hmax
    integer(kind=iwp) :: ip, iq
    Hmax = Zero
    do iq=1,nOrbT
      do ip=iq+1,nOrbT
        if (SO_Is_Rotation(ip,iq)) Hmax = max(Hmax,abs(HR(ip,iq)))
      end do
    end do
  end function Rot_Max

  !> g.x and x.H.x against finite differences of the energy of the
  !> separately normalized states (the expansion) and of the orthonormalized
  !> states (what the next iteration sees; equal for a single state), and
  !> x.H.y = y.H.x; Mixed: compact mode, x and y restricted to IsA
  subroutine FD_Part(Tag,Mixed)
    character(len=*), intent(in) :: Tag
    logical(kind=iwp), intent(in) :: Mixed
    integer(kind=iwp) :: iOrth
    call Random_Rotation(Seed,One,R1)
    call Random_Rotation(Seed,One,R2)
    if (Mixed) then
      R1(:,:) = merge(R1,Zero,IsA)
      R2(:,:) = merge(R2,Zero,IsA)
    end if
    call Random_CI(dc1,3)
    call Random_CI(dc2,5)
    if (Mixed) then
      call OS_HessVec(R1,dc1,HR1,Hdc1,IsA)
      call OS_HessVec(R2,dc2,HR2,Hdc2,IsA)
    else
      call OS_HessVec(R1,dc1,HR1,Hdc1)
      call OS_HessVec(R2,dc2,HR2,Hdc2)
    end if
    gx = Dot_Lower(R1,G0)+sum(dc1(:,:)*gc(:,:))
    xHx = Dot_Lower(R1,HR1)+sum(dc1(:,:)*Hdc1(:,:))
    xHy = Dot_Lower(R1,HR2)+sum(dc1(:,:)*Hdc2(:,:))
    yHx = Dot_Lower(R2,HR1)+sum(dc2(:,:)*Hdc1(:,:))
    ERef = sum(Wt(:)*ESt(:))
    do iOrth=0,1
      Orth = (iOrth == 1)
      if (Orth .and. (count(Wt(:) /= Zero,kind=iwp) < 2)) exit
      Eps = 1.0e-3_wp
      E0 = Energy_At(Zero)
      E1 = Energy_At(Eps)
      E2 = Energy_At(-Eps)
      d1 = (E1-E2)/(Two*Eps)
      h1Eps = (E1+E2-Two*E0)/Eps**2
      E1 = Energy_At(Half*Eps)
      E2 = Energy_At(-Half*Eps)
      d2 = (E1-E2)/Eps
      h2Eps = Four*(E1+E2-Two*E0)/Eps**2
      write(u6,'(1X,4A)') 'SO_Coupled_Check: ',Tag,merge(', orthonormalized states',', normalized states     ',Orth)
      write(u6,'(1X,A,2ES18.10)') 'SO_Coupled_Check: E(0) - sum w c.Hc, nCI =',E0-ERef,real(nCI,kind=wp)
      write(u6,'(1X,A,2ES18.10)') 'SO_Coupled_Check: g.x   anal/FD',gx,(Four*d2-d1)/Three
      write(u6,'(1X,A,2ES18.10)') 'SO_Coupled_Check: x.H.x anal/FD',xHx,(Four*h2Eps-h1Eps)/Three
    end do
    Orth = .false.
    write(u6,'(1X,A,2ES18.10)') 'SO_Coupled_Check: x.H.y, y.H.x ',xHy,yHx
  end subroutine FD_Part

  !> dcx: pseudo-random CI directions, projected (OS_Project)
  subroutine Random_CI(dcx,k)
    real(kind=wp), intent(out) :: dcx(nCI,lRoots)
    integer(kind=iwp), intent(in) :: k
    integer(kind=iwp) :: iC, kS
    do kS=1,lRoots
      do iC=1,nCI
        dcx(iC,kS) = sin(real(k*iC+3*kS,kind=wp))/sqrt(real(nCI,kind=wp))
      end do
    end do
    call OS_Project(dcx)
  end subroutine Random_CI

  function Dot_Lower(A,B) result(Res)
    real(kind=wp), intent(in) :: A(nOrbT,nOrbT), B(nOrbT,nOrbT)
    real(kind=wp) :: Res
    integer(kind=iwp) :: ip, iq
    Res = Zero
    do iq=1,nOrbT
      do ip=iq+1,nOrbT
        Res = Res+A(ip,iq)*B(ip,iq)
      end do
    end do
  end function Dot_Lower

  !> DmS, GmS = sum_I w_I densities of the normalized c_I + x dc1_I (x = 0:
  !> the c_I); Orth: of the orthonormalized ones
  subroutine Weighted_Densities(x)
    real(kind=wp), intent(in) :: x
    integer(kind=iwp) :: kP, kS
    DmS(:,:) = Zero
    GmS(:,:,:,:) = Zero
    do kS=1,lRoots
      if (Wt(kS) == Zero) cycle
      if (x == Zero) then
        cs(:) = Cv(:,kS)
      else
        cs(:) = Cv(:,kS)+x*dc1(:,kS)
      end if
      if (Orth) then
        ! Gram-Schmidt against the averaged states before it (all are
        ! averaged before any state that is not: lowest roots)
        do kP=1,kS-1
          if (Wt(kP) /= Zero) cs(:) = cs(:)-dot_product(Cs_Prev(:,kP),cs)*Cs_Prev(:,kP)
        end do
      end if
      cs(:) = cs(:)/sqrt(dot_product(cs,cs))
      Cs_Prev(:,kS) = cs(:)
      if (.not. Solver_CI_Transition_RDMs(cs,cs,Dsq,Psq)) cycle
      call SO_Sq_Densities(Dsq,Psq,Dm,Gm)
      DmS(:,:) = DmS(:,:)+Wt(kS)*Dm(:,:)
      GmS(:,:,:,:) = GmS(:,:,:,:)+Wt(kS)*Gm(:,:,:,:)
    end do
  end subroutine Weighted_Densities

  !> E at the orbitals CMOx exp(x R1) and the states c_I + x dc1_I
  function Energy_At(x) result(E)
    real(kind=wp), intent(in) :: x
    real(kind=wp) :: E
    call SO_Exp_Rotate(CMOx,nOrbT,R1,x,CRot)
    call SO_Orbitals(CRot)
    call Weighted_Densities(x)
    E = SO_Energy_Dens(DmS,GmS)
  end function Energy_At

end subroutine SO_Coupled_Check

!> Rm: pseudo-random non-redundant rotations (antisymmetric), elements
!> Scal*(x-1/2) with x from the sequence x <- frac(997 x + 0.123) started at Seed
subroutine Random_Rotation(Seed,Scal,Rm)
  real(kind=wp), intent(inout) :: Seed
  real(kind=wp), intent(in) :: Scal
  real(kind=wp), intent(out) :: Rm(nOrbT,nOrbT)
  integer(kind=iwp) :: p_, q_
  Rm(:,:) = Zero
  do p_=1,nOrbT
    do q_=1,p_-1
      if (.not. SO_Is_Rotation(p_,q_)) cycle
      Seed = mod(Seed*997.0_wp+0.123_wp,One)
      Rm(p_,q_) = Scal*(Seed-Half)
      Rm(q_,p_) = -Rm(p_,q_)
    end do
  end do
end subroutine Random_Rotation

!> Check 3: the second-order energy E^(2)(T), U = exp(R) = 1 + T, from
!> the orbital form (Eq. 9) and from the second-order active-space
!> Hamiltonian (Eqs. 22-25) must agree; both approach the exact energy
!> of the orbitals C U with an error O(R^3).
subroutine SO_E2_Check(CMO,D,P)
  real(kind=wp), intent(in) :: CMO(nTot2), D(NACPAR), P(NACPR2)
  integer(kind=iwp) :: iScale, k
  real(kind=wp) :: E2i, E2o, Ex, Scal, Seed
  real(kind=wp), allocatable :: CRot(:), R0(:,:), T(:,:), U(:,:)

  write(u6,'(/,1X,A)') 'SO_E2_Check: second-order energy (Eq. 9 vs Eq. 25) and exact energy'
  call SO_Dense_Setup(D,P)
  call SO_Orbitals(CMO)
  call mma_allocate(R0,nOrbT,nOrbT,Label='R0')
  call mma_allocate(T,nOrbT,nOrbT,Label='T')
  call mma_allocate(U,nOrbT,nOrbT,Label='U')
  call mma_allocate(CRot,nTot2,Label='CRot')
  Seed = 0.71_wp
  call Random_Rotation(Seed,One,R0)
  R0(:,:) = R0(:,:)/maxval(abs(R0))
  Scal = 0.1_wp
  do iScale=1,4
    ! U = exp(Scal R0), T = U - 1
    call SO_Exp_Matrix(nOrbT,R0,Scal,U)
    T(:,:) = U(:,:)
    do k=1,nOrbT
      T(k,k) = T(k,k)-One
    end do
    call SO_Orbitals(CMO)
    E2o = SO_E2_Orbital(T)
    E2i = SO_E2_Integrals(T)
    call Rotate_U()
    call SO_Orbitals(CRot)
    Ex = SO_Energy()
    write(u6,'(1X,A,ES10.2,3(A,ES12.4))') 'SO_E2_Check: |R| =',Scal,'  E2(9)-E2(25) =',E2o-E2i,'  E-E2 =',Ex-E2o, &
                                          '  E2-E0 =',E2o-SO_E2_Ref()
    Scal = Scal/2
  end do
  call mma_deallocate(R0)
  call mma_deallocate(T)
  call mma_deallocate(U)
  call mma_deallocate(CRot)
  call SO_Dense_Free()

  contains

  function SO_E2_Ref() result(E0)
    real(kind=wp) :: E0
    call SO_Orbitals(CMO)
    E0 = SO_Energy()
  end function SO_E2_Ref

  !> CRot = CMO U (U in the global correlated-orbital index, block diagonal)
  subroutine Rotate_U()
    integer(kind=iwp) :: iOffC, iOffG, iSym, n, nB
    CRot(:) = CMO(:)
    iOffC = 0
    iOffG = 0
    do iSym=1,nSym
      n = nOrbSO(iSym)
      nB = nBas(iSym)
      if (n > 0) call DGEMM_('N','N',nB,n,n,One,CMO(iOffC+1),nB,U(iOffG+1:iOffG+n,iOffG+1:iOffG+n),n,Zero, &
                             CRot(iOffC+1),nB)
      iOffC = iOffC+nB**2
      iOffG = iOffG+n
    end do
  end subroutine Rotate_U

end subroutine SO_E2_Check

end module SO_Check_Mod
