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

module kriging_mod

use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Zero, Ten
use Definitions, only: wp, iwp

implicit none
private

! Define and initiate Kriging parameters.

integer(kind=iwp) :: m_t, Max_MicroIterations = 50, nD_In = 0, nInter_Eff = 0, nSet = 1, nspAI = 1, pAI = 2
integer(kind=iwp), protected :: nD = 0, nInter = 0, nPoints = 0
! lower bound on the model curvature used to set the characteristic lengths (see set_l_Array)
real(kind=wp) :: H_min_l = 0.025_wp
real(kind=wp) :: blavAI = Ten, blvAI = Zero, detR, sbmev, sbO, Thr_MicroIterations = 1.0e-8_wp, var
! ThrGrd_GEK: convergence threshold of the micro iterations on the surrogate in GEK_Optimizer.
! Fit_NoAbort: set by a caller of GEK_Optimizer that handles a failed fit itself (and reset after the call); a singular
! GEK correlation matrix in kriging_model then sets Fit_Failed and returns, GEK_Optimizer returns a zero step (UpMeth
! 'KFAIL') instead of aborting; that caller clears Fit_Failed before each call. Defaults = the behaviour of all other
! callers (1e-7, abort).
! RFO_NoAbort: set by a caller of RS_RFO (directly or through GEK_Optimizer) that handles a failed RS-RFO step itself (and
! reset after the call); where RS_RFO would abort (no root with a nonzero last component, or a step element above its
! check threshold, both only after an inaccurate Davidson or with an indefinite matrix) it then sets RFO_Failed and
! returns a zero step (UpMeth 'RFAIL'), and GEK_Optimizer returns a zero step as well; that caller clears RFO_Failed
! before each call. Defaults = the behaviour of all other callers (abort).
real(kind=wp) :: ThrGrd_GEK = 1.0e-7_wp
logical(kind=iwp) :: Fit_Failed = .false., Fit_NoAbort = .false., RFO_Failed = .false., RFO_NoAbort = .false.
logical(kind=iwp) :: anMd = .true., &
                     blaAI = .true., &
                     blAI = .false., &
                     Kriging = .false., &
                     mblAI = .false., &
                     ordinary = .false., &
                     PGEK_On = .false., &
                     R_Chol = .true., &
                     set_l = .false.

integer(kind=iwp), allocatable :: Index_PGEK(:), ipiv_R(:), Model_Type(:)
real(kind=wp), allocatable :: cv(:,:,:), cvMatFder(:), cvMatSder(:), cvMatTder(:), dl(:), full_R(:,:), full_R_Fac(:,:), &
                              gpred(:,:), hpred(:,:,:), Kv(:,:), l(:), layer_U(:,:), lh(:), pred(:), rl(:,:), Rones(:), sb(:), &
                              sigma(:), variance(:), x0(:)
real(kind=wp), allocatable, protected :: dy(:,:), x(:,:), y(:,:)
real(kind=wp), parameter :: eps = 1.0e-13_wp, eps2 = 1.0e-10_wp, h = 1.0e-5_wp

! x, y, dy: Memory for coordinates, value and gradients of the sample points.
! layer_U : Transformation matrix for kriging_layer routines
! eps     : avoid to become singular in 1st der & eps2 in 2nd der
! Inter   : the dimension of the coordinate vector
! nPoints : the total number of sample points for which the value is used or the gradient is used
! nD      : the total number of sample points less for which the gradients are used
!
! We will assume that nD >= 0

public :: Fit_Failed, Fit_NoAbort, H_min_l, RFO_Failed, RFO_NoAbort, ThrGrd_GEK
public :: anMd, blaAI, blAI, blavAI, blvAI, cv, cvMatFder, cvMatSder, cvMatTder, Deallocate_Protected, detR, dl, dy, eps, eps2, &
          full_R, full_R_Fac, gpred, h, hpred, Index_PGEK, ipiv_R, Kriging, kv, l, layer_U, lh, m_t, Max_MicroIterations, mblAI, &
          Model_Type, nD, nD_In, nInter, nInter_Eff, nPoints, nSet, nspAI, ordinary, pAI, PGEK_On, pred, Prep_Kriging, R_Chol, rl, &
          Rones, sb, sbmev, sbO, set_l, sigma, Thr_MicroIterations, var, variance, x, x0, y

contains

subroutine Prep_Kriging(nPoints_In,nInter_In,x_,dy_,y_)

  integer(kind=iwp), intent(in) :: nPoints_In, nInter_In
  real(kind=wp), intent(in) :: x_(nInter_In,nPoints_In), dy_(nInter_In,nPoints_In,nSet), y_(nPoints_In,nSet)
  integer(kind=iwp) :: i, j

  nInter = nInter_In
  nInter_Eff = nInter
  nPoints = nPoints_In
  nD = max(0,min(nD_In,nPoints-nD_In))

  ! Allocate arrays for data or energies, coordinates, and gradients

  call mma_Allocate(x,nInter,nPoints,label='x')
  call mma_Allocate(y,nPoints,nSet,label='y')
  call mma_Allocate(dy,nInter*(nPoints-nD),nSet,label='dy')

  ! The code will use partial GEK with indirect addressing. However,
  ! here we defaults the index array so that it behaves as conventional GEK.

  call mma_Allocate(Index_PGEK,nInter,label='Index_PGEK')
  do i=1,nInter
    Index_PGEK(i) = i
  end do

  ! x is the n-dimensional internal coordinates
  x(:,:) = x_(:,:)
  !write(u6,*) 'x',x
  ! y is the energy
  y(:,:) = y_(:,:)
  !write(u6,*) 'y',y
  ! dy is a vector of Grad-y (eq. (5) ref. gradients of
  ! the energy with respect to the internal coordinates
  !
  ! Note the storage as subblocks of the same component of the
  ! gradient, each subblock running over all nPoints_g which
  ! contributes with gradient values.
  ! This will enable a somewhat simpler code later on in the PGEK case.
  !
  ! At this point we also skip those gradients which we will not use in
  ! the kriging.

  do i=1,nInter
    do j=1,nPoints-nD
      dy(j+(i-1)*(nPoints-nD),:) = dy_(i,j+nD,:)
    end do
  end do

end subroutine Prep_kriging

subroutine Deallocate_protected()

  call mma_Deallocate(x)
  call mma_Deallocate(y)
  call mma_Deallocate(dy)
  call mma_Deallocate(Model_Type,safe='*')

end subroutine Deallocate_protected

end module kriging_mod
