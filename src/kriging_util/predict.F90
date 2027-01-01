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
! Copyright (C) 2019, Gerardo Raggi                                    *
!***********************************************************************

! The energy and its dispersion (gh = 0), the gradient (gh = 1) or the Hessian (gh = 2) of the surrogate model at x0, for
! all nSet surfaces; covarvector(gh) must be called before, for the same x0.
!
! Gradient and Hessian: Kv holds the weights w_p of the values and w_p,k of the gradient components k of the points p. With
! d_p,i = 2(x_p,i-x0_i)/l_i^2, the derivatives F, S, T (first, second, third) of the correlation function with respect to
! the squared scaled distance at the points p, and u_p = sum_k w_p,k d_p,k:
!   g_i  = -sum_p (w_p F_p + S_p u_p) d_p,i - 2/l_i^2 sum_p F_p w_p,i
!   H_ij = sum_p (w_p S_p + T_p u_p) d_p,i d_p,j + B_ij + B_ji + delta_ij 2/l_i^2 sum_p (w_p F_p + S_p u_p),
!   B_ij = 2/l_i^2 sum_p S_p w_p,i d_p,j
! i.e. the derivatives of the covariance vector contracted with the weights without forming them.

subroutine predict(gh)

use kriging_mod, only: cv, cvMatFder, cvMatSder, cvMatTder, full_R_Fac, gpred, hpred, Index_PGEK, ipiv_R, Kv, l, m_t, nD, nInter, &
                       nInter_Eff, nPoints, nSet, ordinary, pred, R_Chol, rl, Rones, sb, sigma, var, variance
use BLAS_wrappers, only: dgemm_, dgemv_
use LAPACK_wrappers, only: dgetrs_, dpotrs_
use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Zero, One, Two, Half
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: gh
integer(kind=iwp) :: INFO, iSet, k
real(kind=wp) :: tsum
real(kind=wp), allocatable :: a(:), B(:), d(:,:), H(:,:), u(:), w(:,:), wd(:,:)

if (gh == 0) then ! calculate the energy and dispersion

  call mma_allocate(B,m_t,label='B')

  ! calculations of Energy and dispersion
  do iSet=1,nSet
    pred(iSet) = sb(iSet)+dot_product(cv,Kv(:,iSet)) ! compute the energy
  end do

  B(:) = cv(:) ! the covariance vector

  ! solve R x = c,  x = R^{-1} c, with the factors of R stored by kriging_model
  if (R_Chol) then
    call DPOTRS_('U',m_t,1,full_R_Fac,m_t,B,m_t,INFO)
  else
    call DGETRS_('N',m_t,1,full_R_Fac,m_t,ipiv_R,B,m_t,INFO)
  end if

  var = One-dot_product(B,cv)

  if (ordinary) then
    tsum = sum(rones(1:m_t))
    var = max(var+(One-dot_product(cv,rones))**2/tsum,Zero)
  end if

  do iSet=1,nSet
    sigma(iSet) = sqrt(var*variance(iSet))
  end do

  call mma_deallocate(B)

else if (gh == 1) then ! calculate the gradient

  call Setup_Distances()
  do iSet=1,nSet
    call Setup_Weights(iSet)
    a(:) = -(Kv(1:nPoints,iSet)*cvMatFder(:)+cvMatSder(:)*u(:))
    call dgemv_('T',nPoints,nInter,One,d,nPoints,a,1,Zero,gpred(:,iSet),1)
    do k=1,nInter
      gpred(k,iSet) = gpred(k,iSet)-Two/l(k)**2*dot_product(cvMatFder(:),w(:,k))
    end do
  end do
  call Free_Distances()

else if (gh == 2) then ! calculate the Hessian

  call Setup_Distances()
  call mma_allocate(wd,nPoints,nInter,label='wd')
  call mma_allocate(H,nInter,nInter,label='H')
  do iSet=1,nSet
    call Setup_Weights(iSet)
    ! H = half of the first term plus B; the Hessian is H + H^T plus the diagonal term
    a(:) = Half*(Kv(1:nPoints,iSet)*cvMatSder(:)+cvMatTder(:)*u(:))
    do k=1,nInter
      wd(:,k) = a(:)*d(:,k)+Two/l(k)**2*cvMatSder(:)*w(:,k)
    end do
    call dgemm_('T','N',nInter,nInter,nPoints,One,wd,nPoints,d,nPoints,Zero,H,nInter)
    tsum = sum(Kv(1:nPoints,iSet)*cvMatFder(:)+cvMatSder(:)*u(:))
    do k=1,nInter
      hpred(:,k,iSet) = H(:,k)+H(k,:)
      hpred(k,k,iSet) = hpred(k,k,iSet)+Two/l(k)**2*tsum
    end do
  end do
  call mma_deallocate(wd)
  call mma_deallocate(H)
  call Free_Distances()

end if

contains

! d(p,k) = 2(x_p,k-x0_k)/l_k^2 for all points and coordinates, from rl of covarvector
subroutine Setup_Distances()

  integer(kind=iwp) :: i

  call mma_allocate(a,nPoints,label='a')
  call mma_allocate(u,nPoints,label='u')
  call mma_allocate(d,nPoints,nInter,label='d')
  call mma_allocate(w,nPoints,nInter,label='w')
  do i=1,nInter
    d(:,i) = Two/l(i)*rl(:,i)
  end do

end subroutine Setup_Distances

! w(p,k): the weights of the gradient components for surface jSet, zero for the first nD points and for the coordinates that
! are not in Index_PGEK (no gradient data); u(p) = sum_k w(p,k) d(p,k)
subroutine Setup_Weights(jSet)

  integer(kind=iwp), intent(in) :: jSet
  integer(kind=iwp) :: i, i_eff, j0

  w(:,:) = Zero
  u(:) = Zero
  do i_eff=1,nInter_Eff
    i = Index_PGEK(i_eff)
    j0 = nPoints+(i_eff-1)*(nPoints-nD)
    w(nD+1:nPoints,i) = Kv(j0+1:j0+nPoints-nD,jSet)
    u(:) = u(:)+w(:,i)*d(:,i)
  end do

end subroutine Setup_Weights

subroutine Free_Distances()

  call mma_deallocate(a)
  call mma_deallocate(u)
  call mma_deallocate(d)
  call mma_deallocate(w)

end subroutine Free_Distances

end subroutine predict
