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

! Unit tests for the prediction of the gradient-enhanced Kriging model
! (kriging_util: covarvector, predict) on a smooth model function:
! - full: gradient and Hessian of two surfaces against central
!   differences of the predicted energy and gradient;
! - partial: the same without the gradients of the first two points and
!   with a subset of the coordinates (PGEK);
! - memory: the model of many coordinates needs memory for the matrices of
!   the model, but not for the derivatives of the covariance vector
!   (m_t*nInter**2 elements), and its Hessian agrees with the
!   differences along one direction.

module test_kriging_mod

use fruit, only: assert_true
use Kriging_mod, only: m_t, nD_In, nInter_Eff, nSet, PGEK_On
use Kriging_Procedures, only: Setup_Kriging
use BLAS_wrappers, only: dgemv_
use stdalloc, only: mma_maxDBLE
use Constants, only: Zero, One, Two, Half
use Definitions, only: wp, iwp

implicit none
private

real(kind=wp), parameter :: Delta = 1.0e-3_wp, Thr = 1.0e-5_wp

public :: test_full, test_memory, test_partial

contains

! The model of nI coordinates from nP points on nSet surfaces
! E = sum_i (h_i x_i^2/2 + x_i^3/20) + x_1 sum_i x_i/10, the second one shifted and scaled;
! Frozen: the coordinates 2, 4, ... are the same in all points (PGEK then leaves out their gradients)
subroutine Setup_Model(nI,nP,Frozen)

  integer(kind=iwp), intent(in) :: nI, nP
  logical(kind=iwp), intent(in) :: Frozen
  integer(kind=iwp) :: i, iP, iS
  real(kind=wp) :: E(nP,nSet), g(nI,nP,nSet), Hd(nI), Scal, x(nI,nP)

  do i=1,nI
    Hd(i) = Half+real(i,kind=wp)/real(nI,kind=wp)
  end do
  do iP=1,nP
    do i=1,nI
      x(i,iP) = Half*sin(real(3*i*iP+iP**2,kind=wp))
    end do
    if (Frozen) x(2::2,iP) = 0.2_wp
  end do
  do iS=1,nSet
    Scal = One/real(iS,kind=wp)
    do iP=1,nP
      E(iP,iS) = Scal*(sum(Half*Hd(:)*x(:,iP)**2+0.05_wp*x(:,iP)**3)+0.1_wp*x(1,iP)*sum(x(:,iP)))+real(iS-1,kind=wp)
      g(:,iP,iS) = Scal*(Hd(:)*x(:,iP)+0.15_wp*x(:,iP)**2+0.1_wp*x(1,iP))
      g(1,iP,iS) = g(1,iP,iS)+Scal*0.1_wp*sum(x(:,iP))
    end do
  end do
  call Setup_Kriging(nP,nI,x,g,E,HDiag=Hd)

end subroutine Setup_Model

! Gradient and Hessian along the direction v at x0, against central differences
subroutine Check_Direction(nI,x0,v,Text)

  integer(kind=iwp), intent(in) :: nI
  real(kind=wp), intent(in) :: x0(nI), v(nI)
  character(len=*), intent(in) :: Text
  integer(kind=iwp) :: iS
  real(kind=wp) :: Em(nSet), Ep(nSet), g(nI,nSet), gm(nI,nSet), gp(nI,nSet), H(nI,nI,nSet), Hv(nI)

  call Gradient_Kriging(x0,g,nI)
  call Hessian_Kriging(x0,H,nI)
  call Energy_Kriging(x0+Delta*v,Ep,nI)
  call Energy_Kriging(x0-Delta*v,Em,nI)
  call Gradient_Kriging(x0+Delta*v,gp,nI)
  call Gradient_Kriging(x0-Delta*v,gm,nI)
  do iS=1,nSet
    call assert_true(abs(dot_product(g(:,iS),v)-(Ep(iS)-Em(iS))/(Two*Delta)) < Thr,Text//': gradient')
    call dgemv_('N',nI,nI,One,H(:,:,iS),nI,v,1,Zero,Hv,1)
    call assert_true(maxval(abs(Hv(:)-(gp(:,iS)-gm(:,iS))/(Two*Delta))) < Thr,Text//': Hessian')
    call assert_true(maxval(abs(H(:,:,iS)-transpose(H(:,:,iS)))) < 1.0e-12_wp,Text//': symmetry')
    call assert_true(maxval(abs(g(:,iS))) > 1.0e-2_wp,Text//': gradient not zero')
  end do

end subroutine Check_Direction

subroutine Check_All(nI,Text)

  integer(kind=iwp), intent(in) :: nI
  character(len=*), intent(in) :: Text
  integer(kind=iwp) :: i
  real(kind=wp) :: v(nI), x0(nI)

  do i=1,nI
    x0(i) = 0.3_wp*cos(real(i,kind=wp))
  end do
  do i=1,nI
    v(:) = Zero
    v(i) = One
    call Check_Direction(nI,x0,v,Text)
  end do

end subroutine Check_All

subroutine test_full()

  integer(kind=iwp), parameter :: nI = 6, nP = 5

  nSet = 2
  call Setup_Model(nI,nP,.false.)
  call assert_true(m_t == nP*(nI+1),'full: all gradients are used')
  call Check_All(nI,'full')
  call Finish_Kriging()
  nSet = 1

end subroutine test_full

subroutine test_partial()

  integer(kind=iwp), parameter :: nI = 6, nP = 7

  nD_In = 2
  PGEK_On = .true.
  call Setup_Model(nI,nP,.true.)
  call assert_true(nInter_Eff == nI/2,'partial: a subset of the coordinates')
  call assert_true(m_t == nP+nInter_Eff*(nP-nD_In),'partial: no gradients for two points')
  call Check_All(nI,'partial')
  call Finish_Kriging()
  nD_In = 0
  PGEK_On = .false.

end subroutine test_partial

subroutine test_memory()

  integer(kind=iwp), parameter :: nI = 60, nP = 6
  integer(kind=iwp) :: i, Mem0, Mem1
  real(kind=wp) :: v(nI), x0(nI)

  call mma_maxDBLE(Mem0)
  call Setup_Model(nI,nP,.false.)
  call mma_maxDBLE(Mem1)
  ! the correlation matrix and its factors, and less than the same once more for all vectors
  call assert_true(Mem0-Mem1 < 3*m_t**2,'memory: size of the model')
  do i=1,nI
    x0(i) = 0.1_wp*cos(real(i,kind=wp))
    v(i) = sin(real(i,kind=wp))/sqrt(real(nI,kind=wp))
  end do
  call Check_Direction(nI,x0,v,'memory')
  call Finish_Kriging()

end subroutine test_memory

end module test_kriging_mod
