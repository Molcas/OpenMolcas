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
!  SO_AH_Step
!
!> @brief
!>   Development orbital step of the two-step optimizer: augmented
!>   Hessian (AH) step with the exact orbital Hessian for fixed CI
!>   coefficients (dense, small systems; MOLCAS_SO_STEP=AH).
!>
!> @details
!> The AH eigenvalue problem
!>   ( 0  g^T ) ( 1 )       ( 1 )
!>   ( g  H   ) ( x ) = eps ( x )
!> (lowest eigenvector) gives the step x over the non-redundant
!> rotations (inactive-active, inactive-secondary, active-secondary);
!> the step is scaled down to the trust radius (largest element).
!> SXCTL still does the bookkeeping of the iteration (energy, Brillouin
!> elements, orbital files); its new orbitals are replaced by C exp(R(x))
!> except in the final iteration.

module SO_AH_Step

use MCSCF_Optimizer, only: Orbital_Step_t
use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Zero
use Definitions, only: wp, iwp, u6

implicit none
private

type, extends(Orbital_Step_t) :: AH_Step_t
  real(kind=wp) :: Trust = 0.3_wp
contains
  procedure :: step => AH_Step
  procedure :: label => AH_Label
end type AH_Step_t

public :: AH_Step_t, Create_AH_Step, SO_AH_Requested

contains

!> Make Step an AH orbital step (Step must not be allocated)
subroutine Create_AH_Step(Step)
  class(Orbital_Step_t), allocatable, intent(inout) :: Step
  allocate(AH_Step_t :: Step)
end subroutine Create_AH_Step

!> Environment variable MOLCAS_SO_STEP, development only (not in the manual;
!> for stress tests over the whole test set): the value AH (any case) selects
!> this augmented-Hessian orbital step for every RASSCF run, whatever the
!> input says. The values WMK and SOSCI are read in Set_Optimizer_Dev
!> (mcscf_optimizer.F90); unset or any other value: no effect.
function SO_AH_Requested() result(Res)
  logical(kind=iwp) :: Res
  integer(kind=iwp) :: iStat, Length
  character(len=8) :: Val
  call get_environment_variable('MOLCAS_SO_STEP',Val,Length,iStat)
  Res = (iStat == 0) .and. ((Val(1:2) == 'AH') .or. (Val(1:2) == 'ah'))
end function SO_AH_Requested

subroutine AH_Step(this,CMO,OCC,D,P,PA,FI,FA,D1A,THMAX,IFINAL)
  use SO_Dense, only: nOrbT, SO_Dense_Free, SO_Dense_Setup, SO_Gradient, SO_HessVec, SO_Is_Rotation, SO_Orbitals, SO_Supported
  use SO_Integrals, only: nOrbSO
  use Orbital_Spaces, only: nBas, nSym, nTot, nTot1, nTot2
  use rasscf_global, only: NACPAR, NACPR2
  use Constants, only: One, Half
  class(AH_Step_t), intent(inout) :: this
  real(kind=wp), intent(inout) :: CMO(nTot2), OCC(nTot), P(NACPR2), FI(nTot1), FA(nTot1)
  real(kind=wp), intent(in) :: D(NACPAR), PA(NACPR2), D1A(nTot2)
  real(kind=wp), intent(out) :: THMAX
  integer(kind=iwp), intent(in) :: IFINAL
  integer(kind=iwp) :: i, info, iOffC, iOffG, iSym, j, k, lWork, n, nB, nPar, p_, q_
  real(kind=wp) :: Scal, XMax
  integer(kind=iwp), allocatable :: Pp(:), Pq(:)
  real(kind=wp), allocatable :: AH(:,:), C0(:), Ev(:), G(:,:), HR(:,:), R(:,:), Rb(:,:), T(:,:), U(:,:), W(:,:), Work(:)

  if ((IFINAL /= 0) .or. (.not. SO_Supported())) then
    call SXCTL(CMO,OCC,D,P,PA,FI,FA,D1A,THMAX,IFINAL)
    return
  end if

  ! the AH step for the current orbitals and densities (before SXCTL,
  ! which reorders P)
  call mma_allocate(C0,nTot2,Label='C0')
  C0(:) = CMO(1:nTot2)
  call SO_Dense_Setup(D,P)
  call SO_Orbitals(C0)
  call mma_allocate(G,nOrbT,nOrbT,Label='G')
  call mma_allocate(HR,nOrbT,nOrbT,Label='HR')
  call mma_allocate(R,nOrbT,nOrbT,Label='R')
  call SO_Gradient(G)
  nPar = 0
  do p_=1,nOrbT
    do q_=1,p_-1
      if (SO_Is_Rotation(p_,q_)) nPar = nPar+1
    end do
  end do
  call mma_allocate(Pp,nPar,Label='Pp')
  call mma_allocate(Pq,nPar,Label='Pq')
  call mma_allocate(AH,nPar+1,nPar+1,Label='AH')
  call mma_allocate(Ev,nPar+1,Label='Ev')
  nPar = 0
  do p_=1,nOrbT
    do q_=1,p_-1
      if (SO_Is_Rotation(p_,q_)) then
        nPar = nPar+1
        Pp(nPar) = p_
        Pq(nPar) = q_
      end if
    end do
  end do
  AH(:,:) = Zero
  do i=1,nPar
    AH(1,i+1) = G(Pp(i),Pq(i))
    AH(i+1,1) = G(Pp(i),Pq(i))
    R(:,:) = Zero
    R(Pp(i),Pq(i)) = One
    R(Pq(i),Pp(i)) = -One
    call SO_HessVec(R,HR)
    do j=1,nPar
      AH(j+1,i+1) = HR(Pp(j),Pq(j))
    end do
  end do
  ! symmetrize (numerical noise) and diagonalize
  AH(:,:) = Half*(AH(:,:)+transpose(AH(:,:)))
  lWork = max(1,3*(nPar+1))
  call mma_allocate(Work,lWork,Label='Work')
  call DSYEV_('V','U',nPar+1,AH,nPar+1,Ev,Work,lWork,info)
  call mma_deallocate(Work)
  if (info /= 0) then
    write(u6,*) 'AH_Step: DSYEV failed, info =',info
    call Abend()
  end if
  ! step = x/x0, limited to the trust radius (largest element); with a
  ! vanishing x0 (negative curvature, small gradient) the eigenvector
  ! direction scaled to the trust radius, downhill
  R(:,:) = Zero
  XMax = Zero
  do i=1,nPar
    XMax = max(XMax,abs(AH(i+1,1)))
  end do
  if (abs(AH(1,1)) > 1.0e-12_wp*XMax) then
    Scal = One/AH(1,1)
    XMax = XMax*abs(Scal)
    if (XMax > this%Trust) Scal = Scal*this%Trust/XMax
  else
    Scal = this%Trust/XMax
    if (dot_product(G_Par(),AH(2:nPar+1,1)) > Zero) Scal = -Scal
    XMax = this%Trust
  end if
  do i=1,nPar
    R(Pp(i),Pq(i)) = Scal*AH(i+1,1)
    R(Pq(i),Pp(i)) = -R(Pp(i),Pq(i))
  end do
  write(u6,'(1X,A,ES12.4,A,ES12.4,A,ES12.4)') 'AH_Step: lowest AH eigenvalue',Ev(1),'  max|step|',min(XMax,this%Trust), &
                                              '  max|g|',maxval(abs(G))
  call SO_Dense_Free()

  ! the bookkeeping of the iteration
  call SXCTL(CMO,OCC,D,P,PA,FI,FA,D1A,THMAX,IFINAL)

  ! new orbitals C0 exp(R), per irrep
  CMO(1:nTot2) = C0(:)
  iOffC = 0
  iOffG = 0
  do iSym=1,nSym
    n = nOrbSO(iSym)
    nB = nBas(iSym)
    if (n > 0) then
      call mma_allocate(U,n,n,Label='U')
      call mma_allocate(T,n,n,Label='T')
      call mma_allocate(W,n,n,Label='W')
      call mma_allocate(Rb,n,n,Label='Rb')
      Rb(:,:) = R(iOffG+1:iOffG+n,iOffG+1:iOffG+n)
      U(:,:) = Zero
      T(:,:) = Zero
      do k=1,n
        U(k,k) = One
        T(k,k) = One
      end do
      do k=1,40
        call DGEMM_('N','N',n,n,n,One/real(k,kind=wp),T,n,Rb,n,Zero,W,n)
        T(:,:) = W(:,:)
        U(:,:) = U(:,:)+T(:,:)
      end do
      call DGEMM_('N','N',nB,n,n,One,C0(iOffC+1),nB,U,n,Zero,CMO(iOffC+1),nB)
      call mma_deallocate(U)
      call mma_deallocate(T)
      call mma_deallocate(W)
      call mma_deallocate(Rb)
    end if
    iOffC = iOffC+nB**2
    iOffG = iOffG+n
  end do
  THMAX = maxval(abs(R))
  call mma_deallocate(C0)
  call mma_deallocate(G)
  call mma_deallocate(HR)
  call mma_deallocate(R)
  call mma_deallocate(Pp)
  call mma_deallocate(Pq)
  call mma_deallocate(AH)
  call mma_deallocate(Ev)

  contains

  function G_Par() result(GP)
    real(kind=wp) :: GP(nPar)
    integer(kind=iwp) :: m
    do m=1,nPar
      GP(m) = G(Pp(m),Pq(m))
    end do
  end function G_Par

end subroutine AH_Step

function AH_Label(this) result(Label)
  class(AH_Step_t), intent(in) :: this
  character(len=16) :: Label
  Label = 'AH (dense)'
  if (this%Trust < Zero) Label = ''
end function AH_Label

end module SO_AH_Step
