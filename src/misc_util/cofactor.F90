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
!  cofactor
!
!> @brief
!>   Return a cofactor from a 4&times;4 matrix.
!> @author Ignacio Fdez. Galv&aacute;n
!>
!> @details
!> Returns a cofactor (determinant of a submatrix) from a 4&times;4 matrix.
!>
!> @param[in] M The matrix
!> @param[in] i The row of the cofactor
!> @param[in] j The column of the cofactor
!>
!> @return The \f$ C_{ij} \f$ cofactor of the matrix \p M
!***********************************************************************

function cofactor(M,i,j)

use Constants, only: One
use Definitions, only: wp, iwp

implicit none
real(kind=wp) :: cofactor
real(kind=wp), intent(in) :: M(4,4)
integer(kind=iwp), intent(in) :: i, j
integer(kind=iwp) :: ii, jj
real(kind=wp) :: A(3,3), f
real(kind=wp), external :: determinant3

! Get the submatrix as four blocks, depending on whether the indices are
! greater or smaller than the element position
do ii=1,i-1
  do jj=1,j-1
    A(ii,jj) = M(ii,jj)
  end do
end do
do ii=1,i-1
  do jj=j+1,4
    A(ii,jj-1) = M(ii,jj)
  end do
end do
do ii=i+1,4
  do jj=1,j-1
    A(ii-1,jj) = M(ii,jj)
  end do
end do
do ii=i+1,4
  do jj=j+1,4
    A(ii-1,jj-1) = M(ii,jj)
  end do
end do
! The cofactor is +1/-1 times the determinant of the submatrix
f = (-One)**(i+j)
cofactor = f*determinant3(A)

end function cofactor
