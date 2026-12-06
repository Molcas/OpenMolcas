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
! Copyright (C) 2013,2014, Ignacio Fdez. Galvan                        *
!***********************************************************************
!  get_eigenvector
!
!> @brief
!>   Find an eigenvector of the \f$ K \f$ matrix, given its eigenvalue.
!> @author Ignacio Fdez. Galv&aacute;n
!>
!> @details
!> Compute the eigenvector of the \f$ K \f$ matrix corresponding to one eigenvalue.
!> @side_effects
!> The matrix \p K is destroyed on output.
!>
!> @param[in,out] K The \f$ K \f$ matrix
!> @param[in]     r The eigenvalue
!> @param[out]    V The eigenvector
!***********************************************************************

subroutine get_eigenvector(K,r,V)

use BLAS_wrappers, only: ddot_
use Constants, only: Zero, One
use Definitions, only: wp, iwp

implicit none
real(kind=wp), intent(inout) :: K(4,4)
real(kind=wp), intent(in) :: r
real(kind=wp), intent(out) :: V(4)
integer(kind=iwp) :: i, j
real(kind=wp) :: n
real(kind=wp), parameter :: thr = 1.0e-12_wp
real(kind=wp), external :: cofactor

! Get the matrix K-rI
K(1,1) = K(1,1)-r
K(2,2) = K(2,2)-r
K(3,3) = K(3,3)-r
K(4,4) = K(4,4)-r
! Find the eigenvector as any non-zero column of adj(K-rI)
n = Zero
do j=1,4
  if (n < thr) then
    ! Since adj(X) is the transpose of the cofactors matrix, we take a row from K
    do i=1,4
      V(i) = cofactor(K,j,i)
    end do
    ! Get the norm of the vector, if not too small, no further vector will be computed
    n = DDot_(4,V,1,V,1)
  end if
end do
! If the norm is still too small, return the identity quaternion (no rotation)
if (n < thr) V(:) = [One,Zero,Zero,Zero]

end subroutine get_eigenvector
