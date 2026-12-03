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

use BLAS_wrappers, only: dgemm_
use stdalloc, only: mma_allocate, mma_deallocate
use Definitions, only: wp, iwp, u6

implicit none
private

public :: SO_Check, SO_Check_Requested, SO_E2_Check, SO_FD_Check

contains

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
  use SO_Integrals, only: nOrbSO, SO_Get_J, SO_Get_K, SO_Integrals_Free, SO_Transform
  use SO_Dense, only: SO_Unblock_D
  use Orbital_Spaces, only: nAsh, nBas, nFro, nIsh, nSym, nTot1, nTot2
  use rasscf_global, only: NACPAR, NACPR2
  use Index_Functions, only: iTri, nTri_Elem
  use Constants, only: Zero, One, Half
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
  use SO_Dense, only: nOrbT, SO_Dense_Free, SO_Dense_Setup, SO_Energy, SO_Gradient, SO_HessVec, SO_Is_Rotation, SO_Orbitals
  use SO_Integrals, only: nOrbSO
  use Orbital_Spaces, only: nBas, nSym, nTot2
  use rasscf_global, only: NACPAR, NACPR2
  use Constants, only: Zero, One, Two, Three, Four, Half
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
    R(:,:) = Zero
    do p_=1,nOrbT
      do q_=1,p_-1
        if (.not. SO_Is_Rotation(p_,q_)) cycle
        Seed = mod(Seed*997.0_wp+0.123_wp,One)
        R(p_,q_) = Seed-Half
        R(q_,p_) = -R(p_,q_)
      end do
    end do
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
    call Rotate(Eps)
    call SO_Orbitals(CRot)
    Ep = SO_Energy()
    call Rotate(-Eps)
    call SO_Orbitals(CRot)
    Em = SO_Energy()
    gFD = (Ep-Em)/(Two*Eps)
    hFD = (Ep+Em-Two*E0)/Eps**2
    ! Richardson extrapolation of the gradient (step Eps/2)
    call Rotate(Half*Eps)
    call SO_Orbitals(CRot)
    Ep = SO_Energy()
    call Rotate(-Half*Eps)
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

  contains

  !> CRot = CMO exp(Fac R), per irrep (Taylor series)
  subroutine Rotate(Fac)
    real(kind=wp), intent(in) :: Fac
    integer(kind=iwp) :: iOffC, iOffG, iSym, k, n, nB
    real(kind=wp), allocatable :: Rb(:,:), T(:,:), U(:,:), W(:,:)
    CRot(:) = CMO(:)
    iOffC = 0
    iOffG = 0
    do iSym=1,nSym
      n = nOrbSO(iSym)
      nB = nBas(iSym)
      if (n > 0) then
        call mma_allocate(U,n,n,Label='U')
        call mma_allocate(T,n,n,Label='T')
        call mma_allocate(Rb,n,n,Label='Rb')
        call mma_allocate(W,n,n,Label='W')
        Rb(:,:) = Fac*R(iOffG+1:iOffG+n,iOffG+1:iOffG+n)
        U(:,:) = Zero
        T(:,:) = Zero
        do k=1,n
          U(k,k) = One
          T(k,k) = One
        end do
        do k=1,30
          call DGEMM_('N','N',n,n,n,One/real(k,kind=wp),T,n,Rb,n,Zero,W,n)
          T(:,:) = W(:,:)
          U(:,:) = U(:,:)+T(:,:)
        end do
        call DGEMM_('N','N',nB,n,n,One,CMO(iOffC+1),nB,U,n,Zero,CRot(iOffC+1),nB)
        call mma_deallocate(U)
        call mma_deallocate(T)
        call mma_deallocate(Rb)
        call mma_deallocate(W)
      end if
      iOffC = iOffC+nB**2
      iOffG = iOffG+n
    end do
  end subroutine Rotate

end subroutine SO_FD_Check

!> Check 3: the second-order energy E^(2)(T), U = exp(R) = 1 + T, from
!> the orbital form (Eq. 9) and from the second-order active-space
!> Hamiltonian (Eqs. 22-25) must agree; both approach the exact energy
!> of the orbitals C U with an error O(R^3).
subroutine SO_E2_Check(CMO,D,P)
  use SO_Dense, only: nOrbT, SO_Dense_Free, SO_Dense_Setup, SO_E2_Integrals, SO_E2_Orbital, SO_Energy, SO_Is_Rotation, SO_Orbitals
  use SO_Integrals, only: nOrbSO
  use Orbital_Spaces, only: nBas, nSym, nTot2
  use rasscf_global, only: NACPAR, NACPR2
  use Constants, only: Zero, One, Half
  real(kind=wp), intent(in) :: CMO(nTot2), D(NACPAR), P(NACPR2)
  integer(kind=iwp) :: iScale, k, p_, q_
  real(kind=wp) :: E2i, E2o, Ex, Scal, Seed
  real(kind=wp), allocatable :: CRot(:), R0(:,:), T(:,:), U(:,:), W(:,:), X(:,:)

  write(u6,'(/,1X,A)') 'SO_E2_Check: second-order energy (Eq. 9 vs Eq. 25) and exact energy'
  call SO_Dense_Setup(D,P)
  call SO_Orbitals(CMO)
  call mma_allocate(R0,nOrbT,nOrbT,Label='R0')
  call mma_allocate(T,nOrbT,nOrbT,Label='T')
  call mma_allocate(U,nOrbT,nOrbT,Label='U')
  call mma_allocate(W,nOrbT,nOrbT,Label='W')
  call mma_allocate(X,nOrbT,nOrbT,Label='X')
  call mma_allocate(CRot,nTot2,Label='CRot')
  R0(:,:) = Zero
  Seed = 0.71_wp
  do p_=1,nOrbT
    do q_=1,p_-1
      if (.not. SO_Is_Rotation(p_,q_)) cycle
      Seed = mod(Seed*997.0_wp+0.123_wp,One)
      R0(p_,q_) = Seed-Half
      R0(q_,p_) = -R0(p_,q_)
    end do
  end do
  R0(:,:) = R0(:,:)/maxval(abs(R0))
  Scal = 0.1_wp
  do iScale=1,4
    ! U = exp(Scal R0) (Taylor), T = U - 1
    U(:,:) = Zero
    X(:,:) = Zero
    do k=1,nOrbT
      U(k,k) = One
      X(k,k) = One
    end do
    do k=1,40
      call DGEMM_('N','N',nOrbT,nOrbT,nOrbT,Scal/real(k,kind=wp),X,nOrbT,R0,nOrbT,Zero,W,nOrbT)
      X(:,:) = W(:,:)
      U(:,:) = U(:,:)+X(:,:)
    end do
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
  call mma_deallocate(W)
  call mma_deallocate(X)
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
