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

subroutine prMom_herm(a,m,n)

use Constants, only: Three
use Definitions, only: wp, iwp, u6

implicit none
character(len=*), intent(in) :: a
integer(kind=iwp), intent(in) :: n
complex(kind=wp), intent(in) :: M(3,n,n)
integer(kind=iwp) :: i, j, l
real(kind=wp) :: R

write(u6,*)
write(u6,'(2a)') 'print: ',a
do i=1,n
  do j=1,i
    R = (abs(M(1,i,j))+abs(M(2,i,j))+abs(M(3,i,j)))/Three
    write(u6,'(A,2I3,A,3(2F16.7,2x), 2F20.7)') 'i j: ',i,j,' <i|O|j>=',(M(l,i,j),l=1,3),R
  end do
  write(u6,*)
end do

end subroutine prMom_herm
