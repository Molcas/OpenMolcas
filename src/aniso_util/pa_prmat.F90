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

subroutine pa_prMat(a,m,n)

use Definitions, only: wp, iwp, u6

implicit none
character(len=*), intent(in) :: a
integer(kind=iwp), intent(in) :: n
complex(kind=wp), intent(in) :: M(n,n)
integer(kind=iwp) :: i, j
character(len=50) :: fmtline

write(u6,*)
write(u6,'(2a)') 'print: ',a
write(fmtline,'(a,i2,a)') '(',n,'(2f12.4,1x))'
do i=1,n
  write(u6,fmtline) (M(i,j),j=1,n)
end do

end subroutine pa_prMat
