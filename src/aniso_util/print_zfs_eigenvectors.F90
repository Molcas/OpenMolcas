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

subroutine print_ZFS_eigenvectors(a,m,n)

use Definitions, only: wp, iwp, u6

implicit none
character, intent(in) :: a
integer(kind=iwp), intent(in) :: n
complex(kind=wp), intent(in) :: M(n,n) ! eigenvectors
integer(kind=iwp) :: i, j, jEnd, k

write(u6,'(/)')
do j=1,n,2
  jEnd = min(n,j+1) ! '|  > |'
  write(u6,'(A,6A)') '--------|',('-----------------------------|',i=j,jEnd)
  write(u6,'(3A,6(6x,a,i3,5x,a))') ' | ',a,'M > |',('ab initio state',i,'|',i=j,jEnd)
  write(u6,'(A,6A)') '--------|',('-- Real ---- Imag --|-Weight-|',i=j,jEnd)

  do i=1,n
    if (mod(n,2) == 1) then
      write(u6,'(1x,A,1x,i2,A,6(2(ES22.14,1x),a,F6.1,1x,a))') '|',-(n-1)/2-(1-i),' > |',(real(M(i,k)),aimag(M(i,k)),'|', &
                                                              100.0_wp*(real(M(i,k))**2+aimag(M(i,k))**2),'%|',k=j,jEnd)
    else
      write(u6,'(A,i3,a,a,6(2(ES22.14,1x),a,F6.1,1x,a))') '|',-(n-1)+2*(i-1),'/2> ','|',(real(M(i,k)),aimag(M(i,k)),'|', &
                                                          100.0_wp*(real(M(i,k))**2+aimag(M(i,k))**2),'%|',k=j,jEnd)
    end if
  end do  !i

  write(u6,'(A,6A)') '--------|',('-----------------------------|',i=j,jEnd)
end do ! j

end subroutine print_ZFS_eigenvectors
