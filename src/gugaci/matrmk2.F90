!***********************************************************************
! This file is part of OpenMolcas.                                     *
!                                                                      *
! OpenMolcas is free software; you can redistribute it and/or modify   *
! it under the terms of the GNU Lesser General Public License, v. 2.1. *
! OpenMolcas is distributed in the hope that it will be useful, but it *
! is provided "as is" and without any express or implied warranties.   *
! For more details see the full text of the license in the file        *
! LICENSE or in <http://www.gnu.org/licenses/>.                        *
!***********************************************************************

subroutine matrmk2(n,k1,k2,indx,p,vb1,vb2,nxb)

use Index_Functions, only: nTri_Elem
use Constants, only: Zero
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: n, k1, k2, indx(30), nxb
real(kind=wp), intent(inout) :: p(465)
real(kind=wp), intent(in) :: vb1(nxb), vb2(nxb)
integer(kind=iwp) :: i, iijj, ij, j, ji, l

do i=k1,k2
  iijj = nTri_Elem(i-1)
  ij = indx(i)
  do j=1,i
    ji = indx(j)
    p(iijj+j) = Zero
    !-------------------------------------------------------------------
    do l=1,n
      !-----------------------------------------------------------------
      p(iijj+j) = p(iijj+j)+vb1(ij+l)*vb2(ji+l)
    end do
  end do
end do

end subroutine matrmk2
