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

subroutine print_CFP_LCLU(n,B,C,print_all)

use Definitions, only: wp, iwp, u6

implicit none
integer(kind=iwp), intent(in) :: n ! dimension of the pseudospin
real(kind=wp), intent(in) :: B(n,0:n), C(n,0:n) ! real and imaginary CF parameters
logical(kind=iwp), intent(in) :: print_all
integer(kind=iwp) :: k, q

!O(m1,m2) = Half*(Om+mQ*Op)
!W(m1,m2) = Half*Onei*(Om-mQ*Op)
write(u6,'(/)')
write(u6,'(A)') repeat('*',80)
write(u6,'(A)') 'The Crystal-Field Hamiltonian:'
write(u6,'(A)') '   Hcf = SUM_{k,q} * [ B(k,q) * O(k,q) +  C(k,q) * W(k,q) ];'
write(u6,'(A)') 'where:'
write(u6,'(A)') '   O(k,q) =  0.5 * ( (-1)**q * Y(k,+q) + Y(k,-q) );'
write(u6,'(A)') '   W(k,q) = -0.5 * ( (-1)**q * Y(k,+q) - Y(k,-q) ) * I;   (I = imaginary unit)'
write(u6,'(A)') '   k - the rank of the ITO, = 2, 4, 6;'
write(u6,'(A)') '   q - the component of the ITO, = 0, 1, 2, ... k;'
write(u6,'(A)') 'These operators have been defined in:'
write(u6,'(A)') '  L. F. Chibotaru, L.Ungur, J. Chem. Phys., 137, 064112 (2012).'

write(u6,'(2A)') repeat('-',59),'|'
write(u6,'(A)') '  k  |  q  |         B(k,q)        |         C(k,q)        |'
if (print_all) then
  do k=2,n-1
    write(u6,'(A)') '-----|-----|-----------------------|-----------------------|'
    do q=0,k
      write(u6,'(2(1x,I2,2x,A),2(ES22.14,1x,A))') k,'|',q,'|',B(k,q),'|',C(k,q),'|'
    end do
  end do
else
  do k=2,n-1,2
    write(u6,'(A)') '-----|-----|-----------------------|-----------------------|'
    do q=0,k
      write(u6,'(2(1x,I2,2x,A),2(ES22.14,1x,A))') k,'|',q,'|',B(k,q),'|',C(k,q),'|'
    end do
  end do
end if
write(u6,'(2A)') repeat('-',59),'|'

end subroutine print_CFP_LCLU
