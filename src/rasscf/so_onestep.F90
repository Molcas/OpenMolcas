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
!  SO_OneStep
!
!> @brief
!>   The fully coupled (orbital + CI) second-order quantities of the
!>   one-step optimizer.
!>
!> @details
!> The (state-averaged) energy E(R,c) = sum_I w_I <c_I|H(R)|c_I>/<c_I|c_I>
!> as a function of the orbital rotation R (orbitals C exp(R)) and the CI
!> updates dc_I (c_I -> c_I + dc_I), expanded at R = 0, dc = 0 (Kreplin,
!> Knowles, Werner, JCP 150, 194106 (2019), Sec. IV; Jensen and Jorgensen,
!> JCP 80, 1204 (1984)):
!>   orbital gradient g_o = SO_Gradient (densities averaged with w_I),
!>   CI gradient     g_I = 2 w_I P (H - E_I) c_I,
!>   H_oo R          = SO_HessVec(R),
!>   H_oc dc         = sum_I w_I 2 G[D^(c_I,dc_I)] (SO_Gradient_Dens with the
!>                     symmetrized transition densities, no inactive part),
!>   (H_co R)_I      = 2 w_I P H~(R) c_I  (H~: SO_First_Order_H),
!>   (H_cc dc)_I     = 2 w_I P (H - E_I) dc_I,
!> E_I = <c_I|H|c_I> (c_I normalized). P removes the components along the
!> averaged states (w_J > 0): rotations among them are redundant for equal
!> weights (the only case supported, OS_Supported); components along the
!> states that are not averaged are variables. The states that are not
!> averaged have no variables (dc_I = 0). P is one Gram-Schmidt pass
!> against the c_J: exact only for mutually orthonormal c_J; OS_Setup
!> orthonormalizes the c_I it reads (Gram-Schmidt in root order).
!> Parametrization: |Psi_I> = exp(R) |c_I + dc_I>, the CSF coefficients
!> c_I + dc_I relative to the ROTATED orbitals C exp(R) (no transformation
!> of the CI vectors with the orbitals; SO_Coupled_Check differentiates the
!> same form). State averaging: the expansion holds for the separately
!> normalized states; the energy of the orthonormalized states (the one the
!> next iteration sees) differs from it at second order by
!> sum_{I/=J} w <dc_I|dc_J> <c_J|H|c_I>, which vanishes for Ritz vectors of
!> the averaged span: OS_Setup therefore rotates the averaged c_I to the
!> eigenvectors of <c_I|H|c_J> (Rayleigh-Ritz, no extra sigma vector).
!> The CI operations go through the solver capabilities (RAS_Solver:
!> Solver_CI_Sigma, Solver_CI_Transition_RDMs), the orbital ones through
!> SO_Dense, with its current orbitals, integrals and densities (set up
!> by the caller: SO_Dense_Setup with the averaged densities of the c_I,
!> SO_Orbitals for the orbitals of the expansion point).
!> The CI operations must succeed once OS_Supported is true (native CI,
!> serial): a failure inside OS_Setup/OS_HessVec is a program error and
!> stops the run (no silently dropped terms).

module SO_OneStep

use RAS_Solver, only: Solver_CI_Length, Solver_CI_No_Access, Solver_CI_Sigma, Solver_CI_Transition_RDMs, Solver_Get_CI
use SO_Dense, only: nAct, nOrbT, SO_First_Order_H, SO_Gradient_Dens, SO_HessVec, SO_HessVec_Fock, SO_HessVec_Mixed, SO_Sq_Densities
use rasscf_global, only: iRoot, lRoots, NAC, nRoots, Weight
use CI_Input, only: HEXS_DEXS_Inp, NACTEL
use CI_Space_Def, only: Space_Removals
use Fock_util_global, only: DoCholesky
use Index_Functions, only: nTri_Elem
use BLAS_wrappers, only: dgemm_
use LAPACK_wrappers, only: dsyev_
use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Zero, One, Two, Half
use Definitions, only: wp, iwp

implicit none
private

!> nCI: length of a CI vector; Cv(:,I) the normalized CI vector of state I
!> (all lRoots states of the solver), Wt(I) its weight (0 if not averaged),
!> ESt(I) = <c_I|H|c_I>, Sig0(:,I) = H c_I; h1, g2: the active Hamiltonian
!> of the expansion point (solver layout, core energy on the diagonal of h1).
!> Public for reading only: Cv, ESt, nCI, Wt are read by the development
!> check SO_Coupled_Check (so_check_mod) and the one-step step (milestone 2);
!> they are set only here (OS_Setup)
integer(kind=iwp) :: nCI = 0
real(kind=wp), allocatable :: Cv(:,:), ESt(:), g2(:), h1(:), Sig0(:,:), Wt(:)

public :: Cv, ESt, nCI, OS_CI_Gradient, OS_Free, OS_HessVec, OS_Project, OS_Setup, OS_Supported, Wt

contains

!> Whether the one-step optimizer (version 1) applies; Why: the reason if not
!> (one line for the output). Needed: Cholesky/RI integrals (the exact
!> orbital Hessian comes from Fock builds of the LK backend, SO_HessVec_Fock),
!> access to the CI vectors and their
!> operations (native CI, serial), active orbitals, no HEXS/DEXS, equal weights, and the averaged states
!> must be the lowest ones (else the CI Hessian 2 P (H - E_I) P has negative
!> directions towards the lower states and the step would leave the root)
function OS_Supported(Why) result(Ok)
  character(len=*), intent(out) :: Why
  logical(kind=iwp) :: Ok
  integer(kind=iwp) :: k
  Ok = .false.
  if (NAC == 0) then
    Why = 'no active orbitals'
    return
  end if
  if (.not. DoCholesky) then
    Why = 'no Cholesky/RI integrals'
    return
  end if
  if (Solver_CI_Length() == 0) then
    Why = Solver_CI_No_Access()
    return
  end if
  do k=1,nRoots
    if (iRoot(k) /= k) then
      Why = 'the averaged states are not the lowest ones'
      return
    end if
    if (Weight(k) /= Weight(1)) then
      Why = 'state averaging with unequal weights'
      return
    end if
  end do
  if (Space_Removals(HEXS_DEXS_Inp)) then
    Why = 'HEXS/DEXS (projected CI space)'
    return
  end if
  Why = ''
  Ok = .true.
end function OS_Supported

!> CI vectors, weights, energies and H c of the states for the active
!> Hamiltonian (h1x, g2x) of the expansion point (solver layout); Ok =
!> .false. (nothing kept, OS_Free) if a CI vector or sigma vector is not
!> available: the caller must not use the one-step quantities then.
!> No_RR (development check only): no Rayleigh-Ritz among the averaged states
subroutine OS_Setup(h1x,g2x,Ok,No_RR)
  real(kind=wp), intent(in) :: h1x(:), g2x(:)
  logical(kind=iwp), intent(out) :: Ok
  logical(kind=iwp), intent(in), optional :: No_RR
  integer(kind=iwp) :: iA, info, jA, jS, kS, nAv
  integer(kind=iwp), allocatable :: Av(:)
  real(kind=wp), allocatable :: Ev(:), Hm(:,:), Rot(:,:), Tmp(:,:), Wk(:)

  call OS_Free()
  Ok = .false.
  nCI = Solver_CI_Length()
  if (nCI == 0) return
  call mma_allocate(Cv,nCI,lRoots,Label='OS_Cv')
  call mma_allocate(Sig0,nCI,lRoots,Label='OS_Sig0')
  call mma_allocate(ESt,lRoots,Label='OS_ESt')
  call mma_allocate(Wt,lRoots,Label='OS_Wt')
  call mma_allocate(h1,size(h1x,kind=iwp),Label='OS_h1')
  call mma_allocate(g2,size(g2x,kind=iwp),Label='OS_g2')
  h1(:) = h1x(:)
  g2(:) = g2x(:)
  do jS=1,lRoots
    if (.not. Solver_Get_CI(jS,Cv(:,jS))) then
      call OS_Free()
      return
    end if
    ! orthonormal to the states before it, normalized
    do kS=1,jS-1
      Cv(:,jS) = Cv(:,jS)-dot_product(Cv(:,kS),Cv(:,jS))*Cv(:,kS)
    end do
    Cv(:,jS) = Cv(:,jS)/sqrt(dot_product(Cv(:,jS),Cv(:,jS)))
    if (.not. Solver_CI_Sigma(h1,g2,Cv(:,jS),Sig0(:,jS))) then
      call OS_Free()
      return
    end if
    ESt(jS) = dot_product(Cv(:,jS),Sig0(:,jS))
    ! the weight as the averaging of the densities (AS_CI_Step)
    Wt(jS) = Zero
    do kS=nRoots,1,-1
      if (iRoot(kS) == jS) then
        Wt(jS) = Weight(kS)
        exit
      end if
    end do
  end do
  ! Rayleigh-Ritz among the averaged states: c_I, H c_I, E_I rotated to the
  ! eigenvectors of <c_I|H|c_J> (equal weights: the averaged energy is unchanged)
  nAv = count(Wt(:) /= Zero,kind=iwp)
  if ((nAv > 1) .and. (.not. present(No_RR))) then
    call mma_allocate(Av,nAv,Label='OS_Av')
    call mma_allocate(Hm,nAv,nAv,Label='OS_Hm')
    call mma_allocate(Ev,nAv,Label='OS_Ev')
    call mma_allocate(Wk,3*nAv,Label='OS_Wk')
    call mma_allocate(Tmp,nCI,nAv,Label='OS_Tmp')
    call mma_allocate(Rot,nCI,nAv,Label='OS_Rot')
    nAv = 0
    do jS=1,lRoots
      if (Wt(jS) == Zero) cycle
      nAv = nAv+1
      Av(nAv) = jS
    end do
    do jA=1,nAv
      do iA=1,nAv
        Hm(iA,jA) = Half*(dot_product(Cv(:,Av(iA)),Sig0(:,Av(jA)))+dot_product(Cv(:,Av(jA)),Sig0(:,Av(iA))))
      end do
    end do
    call DSYEV_('V','U',nAv,Hm,nAv,Ev,Wk,3*nAv,info)
    if (info /= 0) call SysAbendMsg('OS_Setup','Rayleigh-Ritz among the averaged states:','DSYEV failed')
    Tmp(:,:) = Cv(:,Av(:))
    call DGEMM_('N','N',nCI,nAv,nAv,One,Tmp,nCI,Hm,nAv,Zero,Rot,nCI)
    Cv(:,Av(:)) = Rot(:,:)
    Tmp(:,:) = Sig0(:,Av(:))
    call DGEMM_('N','N',nCI,nAv,nAv,One,Tmp,nCI,Hm,nAv,Zero,Rot,nCI)
    Sig0(:,Av(:)) = Rot(:,:)
    ESt(Av(:)) = Ev(:)
    call mma_deallocate(Av)
    call mma_deallocate(Hm)
    call mma_deallocate(Ev)
    call mma_deallocate(Wk)
    call mma_deallocate(Tmp)
    call mma_deallocate(Rot)
  end if
  Ok = .true.
end subroutine OS_Setup

subroutine OS_Free()
  if (allocated(Cv)) call mma_deallocate(Cv)
  if (allocated(Sig0)) call mma_deallocate(Sig0)
  if (allocated(ESt)) call mma_deallocate(ESt)
  if (allocated(Wt)) call mma_deallocate(Wt)
  if (allocated(h1)) call mma_deallocate(h1)
  if (allocated(g2)) call mma_deallocate(g2)
  nCI = 0
end subroutine OS_Free

!> dc <- P dc: components along the averaged states removed, the vectors of
!> the states that are not averaged set to zero
subroutine OS_Project(dc)
  real(kind=wp), intent(inout) :: dc(nCI,lRoots)
  integer(kind=iwp) :: jS, kS
  do jS=1,lRoots
    if (Wt(jS) == Zero) then
      dc(:,jS) = Zero
      cycle
    end if
    do kS=1,lRoots
      if (Wt(kS) /= Zero) dc(:,jS) = dc(:,jS)-dot_product(Cv(:,kS),dc(:,jS))*Cv(:,kS)
    end do
  end do
end subroutine OS_Project

!> CI gradient g_I = 2 w_I P (H - E_I) c_I
subroutine OS_CI_Gradient(gc)
  real(kind=wp), intent(out) :: gc(nCI,lRoots)
  integer(kind=iwp) :: jS
  do jS=1,lRoots
    gc(:,jS) = Two*Wt(jS)*(Sig0(:,jS)-ESt(jS)*Cv(:,jS))
  end do
  call OS_Project(gc)
end subroutine OS_CI_Gradient

!> The coupled Hessian times (R, dc): HR = H_oo R + H_oc dc (antisymmetric,
!> as SO_HessVec), Hdc = H_co R + H_cc dc (projected); dc must be projected
!> (OS_Project). Needs a successful OS_Setup; a failing CI operation stops
!> the run (Fail). Cost: per averaged state two sigma vectors and one
!> transition density, plus one orbital Hessian product. IsA (optional):
!> H_oo = SO_HessVec_Mixed(IsA) (exact for the rotations with an active
!> orbital, the super-CI model for the others; compact mode, after
!> SO_Build_Eff); Fock (optional, .true.): the exact H_oo in the compact mode
!> (SO_HessVec_Fock); without both the exact SO_HessVec (all pairs)
subroutine OS_HessVec(R,dc,HR,Hdc,IsA,Fock)
  real(kind=wp), intent(in) :: R(nOrbT,nOrbT), dc(nCI,lRoots)
  real(kind=wp), intent(out) :: HR(nOrbT,nOrbT), Hdc(nCI,lRoots)
  logical(kind=iwp), intent(in), optional :: IsA(nOrbT,nOrbT), Fock
  integer(kind=iwp) :: jS
  real(kind=wp) :: dEc
  logical(kind=iwp) :: Use_Fock
  real(kind=wp), allocatable :: Dm(:,:), Dsq(:), G(:,:), g2t(:), Gm(:,:,:,:), h1t(:), Psq(:), s(:)

  call mma_allocate(Dsq,nAct**2,Label='OS_Dsq')
  call mma_allocate(Psq,nTri_Elem(nAct**2),Label='OS_Psq')
  call mma_allocate(Dm,nAct,nAct,Label='OS_Dm')
  call mma_allocate(Gm,nAct,nAct,nAct,nAct,Label='OS_Gm')
  call mma_allocate(G,nOrbT,nOrbT,Label='OS_G')
  call mma_allocate(h1t,nTri_Elem(nAct),Label='OS_h1t')
  call mma_allocate(g2t,nTri_Elem(nTri_Elem(nAct)),Label='OS_g2t')
  call mma_allocate(s,nCI,Label='OS_s')

  ! orbital part: H_oo R + H_oc dc
  Use_Fock = .false.
  if (present(Fock)) Use_Fock = Fock
  if (Use_Fock) then
    call SO_HessVec_Fock(R,HR)
  else if (present(IsA)) then
    call SO_HessVec_Mixed(IsA,R,HR)
  else
    call SO_HessVec(R,HR)
  end if
  do jS=1,lRoots
    if (Wt(jS) == Zero) cycle
    if (.not. Solver_CI_Transition_RDMs(Cv(:,jS),dc(:,jS),Dsq,Psq)) call Fail('transition densities')
    call SO_Sq_Densities(Dsq,Psq,Dm,Gm)
    call SO_Gradient_Dens(Dm,Gm,Zero,G)
    HR(:,:) = HR(:,:)+Two*Wt(jS)*G(:,:)
  end do

  ! CI part: H_co R + H_cc dc
  call SO_First_Order_H(R,NACTEL,h1t,g2t,dEc)
  do jS=1,lRoots
    Hdc(:,jS) = Zero
    if (Wt(jS) == Zero) cycle
    if (.not. Solver_CI_Sigma(h1t,g2t,Cv(:,jS),s)) call Fail('sigma vector')
    Hdc(:,jS) = Two*Wt(jS)*s(:)
    if (.not. Solver_CI_Sigma(h1,g2,dc(:,jS),s)) call Fail('sigma vector')
    Hdc(:,jS) = Hdc(:,jS)+Two*Wt(jS)*(s(:)-ESt(jS)*dc(:,jS))
  end do
  call OS_Project(Hdc)

  call mma_deallocate(Dsq)
  call mma_deallocate(Psq)
  call mma_deallocate(Dm)
  call mma_deallocate(Gm)
  call mma_deallocate(G)
  call mma_deallocate(h1t)
  call mma_deallocate(g2t)
  call mma_deallocate(s)

  contains

  !> A CI operation failed although OS_Supported allowed the one-step: program error
  subroutine Fail(What)
    character(len=*), intent(in) :: What
    call SysAbendMsg('OS_HessVec','the CI solver did not give the '//What, &
                     'although it reported access to its CI operations (OS_Supported)')
  end subroutine Fail

end subroutine OS_HessVec

end module SO_OneStep
