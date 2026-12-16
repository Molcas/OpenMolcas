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

subroutine print_ZFS(a,m,n)

use Definitions, only: wp, iwp, u6

implicit none
character(len=*), intent(in) :: a
integer(kind=iwp), intent(in) :: n
complex(kind=wp), intent(in) :: M(n,n)
integer(kind=iwp) :: i, j, jEnd, k

write(u6,'(/)')
write(u6,'(A)') repeat('-',87)
write(u6,'(A)') a
do j=1,n,4
  jEnd = min(n,J+3)
  if (mod(n,2) == 0) then
    ! code for odd N
    write(u6,'(52A)') repeat('-',10),(repeat('-',24),k=j,jEnd),'|'
    write(u6,'(10x,A,50(8x,A,I3,A,7x,A))') '|',('|',2*i-n-1,'/2 >','|',i=j,jEnd)
    write(u6,'(52A)') repeat('-',10),'|',('---- Real ----- Imag --|',k=j,jEnd)
    ! print the matrix
    do i=1,n
      write(u6,'(1x,A,I3,A,1x,A,50(2F11.5,1x,A))') '<',2*i-n-1,'/2','| |',(M(k,i),'|',k=j,jEnd)
    end do
    write(u6,'(52A)') repeat('-',10),(repeat('-',24),k=j,jEnd),'|'

  else
    ! code for odd N

    write(u6,'(52A)') repeat('-',8),(repeat('-',24),k=j,jEnd),'|'
    write(u6,'(8x,A,50(8x,A,I3,A,9x,A))') '|',('|',-(n-1)/2-1+i,' >','|',i=j,jEnd)
    write(u6,'(52A)') repeat('-',8),'|',('---- Real ----- Imag --|',k=j,jEnd)
    do i=1,n
      write(u6,'(1x,A,I3,1x,A,50(2F11.5,1x,A))') '<',-(n-1)/2-1+i,'| |',(M(k,i),'|',k=j,jEnd)
    end do
    write(u6,'(52A)') repeat('-',8),(repeat('-',24),k=j,jEnd),'|'
  end if
end do !j

end subroutine print_ZFS
