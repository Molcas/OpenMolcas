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

subroutine mc0c2a3b(rowa,cola,rowb,colb,rowc,colc,row,isum,col,a,b,c)
! C = C + A*B

use chcc_global, only: mhkey
use BLAS_wrappers, only: dgemm_
use Constants, only: One
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: rowa, cola, rowb, colb, rowc, colc, row, isum, col
real(kind=wp), intent(in) :: A(rowa,cola), B(rowb,colb)
real(kind=wp), intent(inout) :: C(rowc,colc)
integer(kind=iwp) :: j, k

if (mhkey == 1) then
  ! ESSL
  call DGEMM_('N','N',row,col,isum,-One,a,rowa,b,rowb,One,c,rowc)

else
  ! Fortran matrix handling

  do j=1,col
    do k=1,isum
      c(1:row,j) = c(1:row,j)-a(1:row,k)*b(k,j)
    end do
  end do

end if

end subroutine mc0c2a3b
