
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

! gh = 0: the covariance vector cv between the energy at x0 and the data; gh = 1, 2: only what predict needs for the
! gradient and the Hessian at x0, the scaled distances rl and the derivatives of the correlation function (cvMatFder,
! cvMatSder, cvMatTder). The derivatives of the covariance vector (m_t times nInter or nInter^2 elements) are not formed,
! predict contracts them directly with the weights.

subroutine covarVector(gh)

use kriging_mod, only: cv, cvMatFder, cvMatSder, cvMatTder, dl, Index_PGEK, l, nD, nInter, nInter_Eff, nPoints, rl, x, x0
#ifdef _DEBUGPRINT_
use kriging_mod, only: m_t
#endif
use stdalloc, only: mma_allocate, mma_deallocate
use Constants, only: Zero, Two
use Definitions, only: wp, iwp, u6

implicit none
integer(kind=iwp), intent(in) :: gh
integer(kind=iwp) :: i, i0, i1, i_eff
real(kind=wp), allocatable :: diffxi(:)

call defdlrl()

! Covariant Vector in kriging - First part of eq (4) in ref.
if (gh == 0) then

  call mma_Allocate(diffxi,nPoints,label='diffxi')
  cv(:) = Zero
  call matern(dl,cv(1:nPoints),nPoints,1)
  call matderiv(1,dl,cvMatFDer,nPoints,1)
  do i_eff=1,nInter_eff
    i = Index_PGEK(i_eff)
    ! 1st derivatives second part of eq. (4)
    diffxi(:) = Two*rl(:,i)/l(i)
    i0 = nPoints+1+(i_eff-1)*(nPoints-nD)
    i1 = i0+(nPoints-nD)-1
    cv(i0:i1) = cvMatFder(1+nD:nPoints)*diffxi(1+nD:nPoints)
  end do
  call mma_deallocate(diffxi)
# ifdef _DEBUGPRINT_
  call RecPrt(' The covector for energies','(12(1x,ES10.3))',cv,m_t,1)
# endif

! Covariant vector in Gradient Enhanced Kriging
else if (gh == 1) then

  call matderiv(1,dl,cvMatFder,nPoints,1)
  call matderiv(2,dl,cvMatSder,nPoints,1)

else if (gh == 2) then

  ! print *,'covar vector calling deriv(3) for Kriging Hessian'
  call matderiv(1,dl,cvMatFder,nPoints,1)
  call matderiv(2,dl,cvMatSder,nPoints,1)
  call matderiv(3,dl,cvMatTder,nPoints,1)

else
  write(u6,*) ' Illegal value of gh:',gh
  call Abend()
end if

contains

subroutine defdlrl()

  integer(kind=iwp) :: i, j

  dl(:) = Zero
  do i=1,nInter
    do j=1,nPoints
      rl(j,i) = (x(i,j)-x0(i))/l(i)
    end do
    dl(:) = dl(:)+rl(:,i)**2
  end do

end subroutine defdlrl

end subroutine covarvector
