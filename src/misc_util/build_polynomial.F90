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
! build_polynomial
!
!> @brief
!>   Calculate the coefficients for the characteristic polynomial.
!> @author Ignacio Fdez. Galv&aacute;n
!>
!> @details
!> Calculate the coefficients for the characteristic polynomial of the \f$ K \f$
!> matrix directly from the elements of the \f$ M \f$ matrix.
!>
!> @param[in]  M Inner product matrix
!> @param[out] P The polynomial coefficients
!***********************************************************************

subroutine build_polynomial(M,P)

use BLAS_wrappers, only: ddot_
use Constants, only: Zero, One, Two, Eight
use Definitions, only: wp

implicit none
real(kind=wp), intent(in) :: M(3,3)
real(kind=wp), intent(out) :: P(5)
real(kind=wp) :: a1, a2, a3, a4, a5, a6
real(kind=wp), external :: determinant3

! The x^4 and x^3 coefficients are constant
P(5) = One
P(4) = Zero
! The x^2 coefficient is the sum of all squared elements, times -2
P(3) = -Two*DDot_(9,M,1,M,1)
! The x^1 coefficient is the determinant of M, times -8
P(2) = -Eight*determinant3(M)
! The x^0 coefficient has a rather cumbersome expansion
a1 = (M(1,2)**2+M(1,3)**2-M(2,1)**2-M(3,1)**2)**2
a2 = (-M(1,1)**2+M(2,2)**2+M(3,3)**2+M(2,3)**2+M(3,2)**2-Two*(M(2,2)*M(3,3)-M(2,3)*M(3,2)))* &
     (-M(1,1)**2+M(2,2)**2+M(3,3)**2+M(2,3)**2+M(3,2)**2+Two*(M(2,2)*M(3,3)-M(2,3)*M(3,2)))
a3 = (-(M(1,3)+M(3,1))*(M(2,3)-M(3,2))+(M(1,2)-M(2,1))*(M(1,1)-M(2,2)-M(3,3)))* &
     (-(M(1,3)-M(3,1))*(M(2,3)+M(3,2))+(M(1,2)-M(2,1))*(M(1,1)-M(2,2)+M(3,3)))
a4 = (-(M(1,3)+M(3,1))*(M(2,3)+M(3,2))-(M(1,2)+M(2,1))*(M(1,1)+M(2,2)-M(3,3)))* &
     (-(M(1,3)-M(3,1))*(M(2,3)-M(3,2))-(M(1,2)+M(2,1))*(M(1,1)+M(2,2)+M(3,3)))
a5 = ((M(1,2)+M(2,1))*(M(2,3)+M(3,2))+(M(1,3)+M(3,1))*(M(1,1)-M(2,2)+M(3,3)))* &
     (-(M(1,2)-M(2,1))*(M(2,3)-M(3,2))+(M(1,3)+M(3,1))*(M(1,1)+M(2,2)+M(3,3)))
a6 = ((M(1,2)+M(2,1))*(M(2,3)-M(3,2))+(M(1,3)-M(3,1))*(M(1,1)-M(2,2)-M(3,3)))* &
     (-(M(1,2)-M(2,1))*(M(2,3)+M(3,2))+(M(1,3)-M(3,1))*(M(1,1)+M(2,2)-M(3,3)))
P(1) = a1+a2+a3+a4+a5+a6

end subroutine build_polynomial
