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

subroutine kriging_model()

#define _DPOSV_
! Use DPOSV since the matrix A is symmetric and have positive eigenvalues.
! DGESV is an alternative backup if there for some reasons is a problem. It is the general solver for a
! general matrix, and is slower than the DPOSV option.

use kriging_mod, only: blaAI, blAI, blavAI, blvAI, detR, dy, Fit_Failed, Fit_NoAbort, full_R, full_R_Fac, Index_PGEK, Kv, lh, m_t, &
                       mblAI, Model_Type, nD, nInter_Eff, nPoints, nSet, ordinary, R_Chol, Rones, sb, sbmev, sbO, variance, y
use BLAS_wrappers, only: ddot_
use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Zero, One
#ifdef _DPOSV_
use LAPACK_wrappers, only: dposv_, dpotrs_
use Constants, only: Two
#else
use kriging_mod, only: ipiv_R
use LAPACK_wrappers, only: dgesv_, dgetrs_
#endif
use Definitions, only: wp, iwp, u6

implicit none
integer(kind=iwp) :: i, i_eff, ie, iee, INFO, is, ise, iSet, mt
integer(kind=iwp), allocatable :: IPIV(:) ! ipiv the pivot indices that define the permutation matrix
real(kind=wp), allocatable :: A(:,:), B(:)

call mma_Allocate(B,m_t,label='B')      ! the f vector
call mma_Allocate(A,m_t,m_t,label='A')  ! the correlation matrix
call mma_Allocate(IPIV,m_t,label='IPIV')

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

B(1:nPoints) = One    ! the f vector, the value part
B(nPoints+1:) = Zero  ! the f vector, the gradient part

A(:,:) = full_r(:,:)  ! the correlation matrix

#ifdef _DEBUGPRINT_
call RecPrt('f',' ',B,1,m_t)
call RecPrt('PSI',' ',A,m_t,m_t)
#endif

! Now form (A^{-1} f) (to be used for the computation of the dispersion)

INFO = 0
#ifdef _DPOSV_
! Cholesky decomposition, A=LL^T
call DPOSV_('U',m_t,1,A,m_t,B,m_t,INFO)
#else
! LU decomposition, A=LU
call DGESV_(m_t,1,A,m_t,IPIV,B,m_t,INFO)
#endif

if ((INFO /= 0) .and. Fit_NoAbort) then
  ! the caller of GEK_Optimizer asked for a failure flag instead of the abort
  Fit_Failed = .true.
  call mma_Deallocate(B)
  call mma_Deallocate(A)
  call mma_Deallocate(IPIV)
  return
end if
if (INFO /= 0) then
  write(u6,*) 'kriging_model: INFO /= 0'
  write(u6,*) 'kriging_model: INFO=',INFO
  call Abend()
end if

#ifdef _DEBUGPRINT_
write(u6,*) 'Info=',Info
write(u6,*) 'nPoints=',nPoints
call RecPrt('PSI^{-1}',' ',A,m_t,m_t)
call RecPrt('X=PSI^{-1}f',' ',B,1,m_t)
#endif

rones(:) = B(:)  ! Move result over to storage for later use, (R^{-1} f)

! Store the factors of R for all later solves with R (below, and in predict for the dispersion),
! instead of refactorizing R for every right-hand side.
full_R_Fac(:,:) = A(:,:)
#ifdef _DPOSV_
R_Chol = .true.
#else
R_Chol = .false.
ipiv_R(:) = IPIV(:)
#endif

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

! Compute contribution to the expression for the liklihood function.
!
! Now A contains the factors L and U from the factorization A = P*L*U as computed by DGESV
! Where L in the lower triangular matrix with 1 in the diagonal and U is the upper
! triangular matrix of A thus the determinant of A is giving by multipling its diagonal

detR = Zero
do i=1,m_t
# ifdef _DPOSV_
  detR = detR+Two*log(A(i,i))
# else
  detR = detR+log(abs(A(i,i)))
# endif
end do

! Now work on the trend function and the vector with the values and gradients, the generalized y vector
!
!  sb   : mu, the trend function
!  rones: (R^{-1} f)
!  kv   :  R^{-1} (y - mu f)

!***********************************************************************
!
! 1) Establish the trend function (baseline), mu.
!
!***********************************************************************

if (blaAI) then  ! This is the default.

  ! Make sure the base line is above any data point, this to make sure the surrogate model is bound.

  sb(:) = -huge(sb(1))
  do iSet=1,nSet
    if (allocated(Model_Type)) then
      mt = Model_Type(iSet)
    else
      mt = 1
    end if
    select case (mt)
      case (1) ! default
        do i=1,nPoints
          sb(iSet) = max(sb(iSet),y(i,iSet)+blavAI)
        end do
      case (2) ! coupling
        sb(iSet) = Zero
    end select
  end do

else if (mblAI) then

  if (nSet > 1) call Abend()
  sb(1) = sbmev

else if (blAI) then

  if (nSet > 1) call Abend()
  sb(1) = blvAI

else

  if (nSet > 1) call Abend()
  ! Derived according to ordinary kriging

  ordinary = .true.

  ! Note dy only contains gradients for the set of points which we are considering
  ! B(:) = [y(:),dy(:)]  original code before PGEK implementation

  B(1:nPoints) = y(1:nPoints,1)
  do i_eff=1,nInter_eff
    i = Index_PGEK(i_eff)
    is = (i-1)*(nPoints-nD)+1
    ise = nPoints+(i_eff-1)*(nPoints-nD)+1
    ie = is+(nPoints-nD)-1
    iee = ise+(nPoints-nD)-1
    B(ise:iee) = dy(is:ie,1)
  end do

# ifdef _DEBUGPRINT_
  write(u6,*) DDot_(m_t,rones,1,B,1),sum(rones(1:nPoints))
# endif
  ! mu = (f R^{-1} y) /(f R^{-1} f)
  sbO = DDot_(m_t,rones,1,B,1)/sum(rones(1:nPoints))

  sb(1) = sbO
end if

!***********************************************************************
!
! 2) form the value vector, kv = (y - mu f)
!
!***********************************************************************
!
! B(1:m_t) = [y(1:nPoints)-sb,dy(1:nInter*(nPoints-nD))]

do iSet=1,nSet
  ! the values
  B(1:nPoints) = y(1:nPoints,iSet)-sb(iSet)
  ! the gradients
  do i_eff=1,nInter_eff
    i = Index_PGEK(i_eff)
    is = +(i-1)*(nPoints-nD)+1
    ise = nPoints+(i_eff-1)*(nPoints-nD)+1
    ie = is+(nPoints-nD)-1
    iee = ise+(nPoints-nD)-1
    B(ise:iee) = dy(is:ie,iSet)
  end do

# ifdef _DEBUGPRINT_
  write(u6,*) 'sb,ln(det|PSI|)=',sb(iSet),detR
  call RecPrt('[y-sb,dy]','(12(1x,ES10.3))',B,1,m_t)
# endif

  Kv(:,iSet) = B(:)  ! The value vector

# ifdef _DEBUGPRINT_
  write(u6,*) 'iSet=',iSet
  call RecPrt('Kv',' ',Kv(:,iSet),1,m_t)
# endif

  !*********************************************************************
  !
  ! Solve R x = (y - mu f), i.e. x = R^{-1} (y - mu f)

# ifdef _DPOSV_
  call DPOTRS_('U',m_t,1,full_R_Fac,m_t,Kv(:,iSet),m_t,INFO)
# else
  call DGETRS_('N',m_t,1,full_R_Fac,m_t,ipiv_R,Kv(:,iSet),m_t,INFO)
# endif

  ! Compute the dispersion
  !
  ! s^2 = (y - mu f) R^{-1} (y - mu f) / n

  variance(iSet) = dot_product(B,Kv(:,iSet))/real(m_t,kind=wp)

  ! compute the value of the likelihood function

  lh(iSet) = variance(iSet)*exp(detR/real(m_t,kind=wp))

# ifdef _DEBUGPRINT_
  write(u6,*) 'Variance=',Variance(iSet)
  write(u6,*) 'Info=',Info
  write(u6,*) 'lh=',lh
  call RecPrt('X=A^{-1}Kv','(5(ES15.7,2X))',Kv(:,iSet),1,m_t)
# endif

end do

call mma_Deallocate(B)
call mma_Deallocate(A)
call mma_Deallocate(IPIV)

end subroutine kriging_model
