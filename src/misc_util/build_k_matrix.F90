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
!  build_K_matrix
!
!> @brief
!>   Build the key matrix \f$ K \f$ from the \f$ M \f$ matrix.
!> @author Ignacio Fdez. Galv&aacute;n
!>
!> @details
!> Build the key matrix \f$ K \f$ from the inner product matrix \f$ M \f$ matrix.
!>
!> @param[in]  M Inner product matrix
!> @param[out] K Key matrix \f$ K \f$
!***********************************************************************

subroutine build_K_matrix(M,K)

use Definitions, only: wp, iwp

implicit none
real(kind=wp), intent(in) :: M(3,3)
real(kind=wp), intent(out) :: K(4,4)
integer(kind=iwp) :: i, j

! Compute the unique elements
K(1,1) = M(1,1)+M(2,2)+M(3,3)
K(1,2) = M(2,3)-M(3,2)
K(1,3) = M(3,1)-M(1,3)
K(1,4) = M(1,2)-M(2,1)
K(2,2) = M(1,1)-M(2,2)-M(3,3)
K(2,3) = M(1,2)+M(2,1)
K(2,4) = M(1,3)+M(3,1)
K(3,3) = M(2,2)-M(1,1)-M(3,3)
K(3,4) = M(2,3)+M(3,2)
K(4,4) = M(3,3)-M(1,1)-M(2,2)
! Make the matrix symmetric
do i=2,4
  do j=1,i-1
    K(i,j) = K(j,i)
  end do
end do

end subroutine build_K_matrix
