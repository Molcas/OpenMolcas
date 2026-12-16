!************************************************************************
!* This file is part of OpenMolcas.                                     *
!*                                                                      *
!* OpenMolcas is free software; you can redistribute it and/or modify   *
!* it under the terms of the GNU Lesser General Public License, v. 2.1. *
!* OpenMolcas is distributed in the hope that it will be useful, but it *
!* is provided "as is" and without any express or implied warranties.   *
!* For more details see the full text of the license in the file        *
!* LICENSE or in <http://www.gnu.org/licenses/>.                        *
!************************************************************************

!----------------------------------------------------------------------!
!           HIGH LEVEL VERIFICATION SUBROUTINE
!----------------------------------------------------------------------!

subroutine check_hermiticity_moment(n,moment,dbg)

use Constants, only: cZero
use Definitions, only: wp, iwp, u6

implicit none
integer(kind=iwp), intent(in) :: n
complex(kind=wp), intent(in) :: moment(3,n,n)
logical(kind=iwp), intent(in) :: dbg
integer(kind=iwp) :: i, j, l
complex(kind=wp) :: c

! build difference SUM ( M ATRIX(i,j) - CONJG(MATRIX(j,i)) )
c = cZero
do i=1,n
  do j=1,n
    if (i == j) cycle
    do l=1,3
      c = c+moment(l,i,j)-conjg(moment(l,j,i))
    end do
  end do
end do
if (dbg) write(u6,'(A,2ES22.14)') 'check_hermiticity_moment::  trace of A(i,j)-CONJG(A(j,i)) = ',c
if (abs(c) > 1.0e-6_wp) then
  call WarningMessage(1,'check_hermiticity_moment:: trace of M(:,i,j)-CONJG(A(:,j,i)) is larger than 1.0e-6. '// &
                      'The hermiticity of input moment is not quite fulfilled')
else
  write(u6,'(A,ES22.14)') 'check_hermiticity_moment:  The input moment passes the hermiticity test.'
end if

end subroutine check_hermiticity_moment
