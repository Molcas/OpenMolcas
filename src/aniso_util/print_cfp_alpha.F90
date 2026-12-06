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

subroutine print_CFP_alpha(nlanth,n,B,C)

use Constants, only: One
use Definitions, only: wp, iwp, u6

implicit none
integer(kind=iwp), intent(in) :: nlanth, n  ! number of the lanthanide, dimension of the pseudospin
real(kind=wp), intent(in) :: B(n,0:n), C(n,0:n) ! real and imaginary CF parameters
!logical(kind=iwp), intent(in), optional :: print_all
integer(kind=iwp) :: k, q
real(kind=wp) :: a(6)

call set_an(nlanth,a)

!O(m1,m2) = Half*(Om+mQ*Op)
!W(m1,m2) = Half*Onei*(Om-mQ*Op)
write(u6,'(/)')
write(u6,'(A)') repeat('*',80)
write(u6,'(A)') 'The Crystal-Field Hamiltonian:'
write(u6,'(A)') '   Hcf = SUM_{k,q} alpha(k) * [ B(k,q) * O(k,q) +  C(k,q) * W(k,q) ];'
write(u6,'(A)') 'where:'
write(u6,'(A)') '   O(k,q) =  0.5 * ( (-1)**q * Y(k,+q) + Y(k,-q) );'
write(u6,'(A)') '   W(k,q) = -0.5 * ( (-1)**q * Y(k,+q) - Y(k,-q) ) * I;   (I = imaginary unit)'
write(u6,'(A)') '   k - the rank of the ITO, = 2, 4, 6;'
write(u6,'(A)') '   q - the component of the ITO, = 0, 1, 2, ... k;'
write(u6,'(A)') '   alpha(k) - Stevens coefficients;'
write(u6,'(A)') 'These operators have been defined in:'
write(u6,'(A)') '  L. F. Chibotaru, L.Ungur, J. Chem. Phys., 137, 064112 (2012).'

write(u6,'(2A)') repeat('-',76),'|'
write(u6,'(A)') '  k  |  q  |    1/alpha(k)  |         B(k,q)        |         C(k,q)        |'
do k=2,6,2
  if (abs(A(k)) > tiny(A)) then
    write(u6,'(A)') '-----|-----|----------------|-----------------------|-----------------------|'
    do q=0,k
      if (q == k/2) then
        write(u6,'(2(2x,I1,2x,A),F14.5,2x,A,2(ES22.14,1x,A))') k,'|',q,'|',One/a(k),'|',B(k,q)/a(k),'|',C(k,q)/a(k),'|'
      else
        write(u6,'(2(2x,I1,2x,A),16x,A,2(ES22.14,1x,A))') k,'|',q,'|','|',B(k,q)/a(k),'|',C(k,q)/a(k),'|'
      end if
    end do
  end if
end do
write(u6,'(2A)') repeat('-',76),'|'

end subroutine print_CFP_alpha
