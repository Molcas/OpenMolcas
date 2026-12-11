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

subroutine print_ZFS_naoya(A,M,N)

use Definitions, only: wp, iwp, u6

implicit none
character, intent(in) :: a
integer(kind=iwp), intent(in) :: N ! dimension of the pseudospin
complex(kind=wp), intent(in) :: M(n,n) ! complex parameters to print
integer(kind=iwp) :: i, j, jEnd, k
real(kind=wp) :: Mi(n), Mr(n), Weight(n)

write(u6,'(/)')
do j=1,n,2
  jEnd = min(n,j+1) ! '|  > |'
  if (j == 1) write(u6,'(13A)') '--------|',(repeat('-',58),'|',i=j,jEnd)
  write(u6,'(3A,6(16x,a,i3,24x,a))') ' | ',a,'M > |',('ab initio state',i,'|',i=j,jEnd)
  write(u6,'(A,6A)') '--------|',('-------  Real  -------|------  Imaginary  -------|-Weight-|',i=j,jEnd)

  do i=1,n
    ! fix the sign:
    do k=j,jEnd
      Mr(k) = real(M(i,k))
      Mi(k) = aimag(M(i,k))
      Weight(k) = 100.0_wp*(Mr(k)*Mr(k)+Mi(k)*Mi(k))
    end do

    ! print it
    if (mod(n,2) == 1) then
      write(u6,'(1x,A,1x,i2,A,2(SP,2(1x,ES21.14,1x),a,S,F6.1,1x,a))') '|',-(n-1)/2-(1-i),' > |', &
                                                                      (Mr(k),Mi(k),'*I |',Weight(k),'%|',k=j,jEnd)
    else
      write(u6,'(A,i3,a,a,2(SP,2(1x,ES21.14,1x),a,S,F6.1,1x,a))') '|',-(n-1)+2*(i-1),'/2> ','|', &
                                                                  (Mr(k),Mi(k),'*I |',Weight(k),'%|',k=j,jEnd)
    end if
  end do ! i

  write(u6,'(13A)') '--------|',(repeat('-',58),'|',i=j,jEnd)
end do ! j

end subroutine print_ZFS_naoya
