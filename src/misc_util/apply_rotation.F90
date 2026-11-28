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
!  apply_rotation
!
!> @brief
!>   Rotate a structure with a quaternion.
!> @author Ignacio Fdez. Galv&aacute;n
!>
!> @details
!> Apply a rotation, given by a unit quaternion, to all atoms in a structure.
!>
!> @param[in,out] x   Cartesian coordinates of the structure
!> @param[in]     nAt Number of atoms in the structure
!> @param[in]     q   A unit quaternion representing a rotation
!***********************************************************************

subroutine apply_rotation(x,nAt,q)

use Constants, only: Two
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: nAt
real(kind=wp), intent(inout) :: x(3,nAt)
real(kind=wp), intent(in) :: q(4)
integer(kind=iwp) :: i, iAt
real(kind=wp) :: MRot(3,3), v(3)
real(kind=wp), external :: DDot_

! Compute the rotation matrix from the quaternion
! (transposed or not, that depends on the rotation direction
!  and storage order... this version seems to work)
MRot(1,1) = q(1)**2+q(2)**2-q(3)**2-q(4)**2
MRot(2,2) = q(1)**2-q(2)**2+q(3)**2-q(4)**2
MRot(3,3) = q(1)**2-q(2)**2-q(3)**2+q(4)**2
MRot(2,1) = Two*(q(2)*q(3)+q(1)*q(4))
MRot(1,2) = Two*(q(2)*q(3)-q(1)*q(4))
MRot(3,2) = Two*(q(3)*q(4)+q(1)*q(2))
MRot(2,3) = Two*(q(3)*q(4)-q(1)*q(2))
MRot(1,3) = Two*(q(2)*q(4)+q(1)*q(3))
MRot(3,1) = Two*(q(2)*q(4)-q(1)*q(3))
! Apply the matrix to every atom in the structure
do iAt=1,nAt
  v(:) = x(:,iAt)
  do i=1,3
    x(i,iAt) = DDot_(3,MRot(:,i),1,v,1)
  end do
end do

end subroutine apply_rotation
