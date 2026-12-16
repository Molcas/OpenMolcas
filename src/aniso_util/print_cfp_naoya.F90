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

subroutine print_CFP_naoya(N,A,print_all)

use Definitions, only: wp, iwp, u6

implicit none
integer(kind=iwp), intent(in) :: N ! dimension of the pseudospin
complex(kind=wp), intent(in) :: A(n-1,-(n-1):n-1) ! complex parameters to print
logical(kind=iwp), intent(in) :: print_all
integer(kind=iwp) :: k, q
real(kind=wp) :: Ai, Ar

write(u6,'(/)')
write(u6,'(A)') repeat('*',80)
write(u6,'(A)') 'The Crystal-Field Hamiltonian:'
write(u6,'(A)')
write(u6,'(A)') '   Hcf = SUM_{k,q} * [ B(k,q) * O(k,q) ];'
write(u6,'(A)')
write(u6,'(A)') ' where:'
write(u6,'(A)') '   O(k,q) =  Irreducible Tensor Operators'
write(u6,'(A)') '             defined as follows:'
write(u6,'(A)')
write(u6,'(A)') '          Y(k,q)             CG(J,M2,k,q,J,M1)'
write(u6,'(A)') ' < J,M1 | ------ | J,M2 >  = -----------------'
write(u6,'(A)') '          Y(k,0)              CG(J,J,k,0,J,J)'
write(u6,'(A)')
write(u6,'(A)') '  CG - Clebsch-Gordan Coefficient:'
write(u6,'(A)') '                            c,gm'
write(u6,'(A)') '      CG(a,al,b,bt,c,gm) = C'
write(u6,'(A)') '                            a,al,b,bt'
write(u6,'(A)')
write(u6,'(A)') '   k - the rank of the ITO, = 2, 4, 6, 8, 10, 12.'
write(u6,'(A)') '   q - the component of the ITO, = -k, -k+1, ... 0, 1, ... k;'
! thee table:
write(u6,'(2A)') repeat('-',59),'|'
write(u6,'(A,11x,A,12x,A)') '  k |  q  |','Complex parameter  A(k,q)','|'
write(u6,'(A)') '----|-----|--------  Real  ------|-----  Imaginary  -------|'

if (print_all) then
  do k=2,N-1
    do q=-k,k
      Ar = real(A(k,q))
      Ai = aimag(A(k,q))

      write(u6,'((1x,I2,1x,A),(1x,I3,1x,A),SP,ES21.14,1x,ES21.14,A)') k,'|',q,'| ',Ar,Ai,' *I |'

    end do
    if (k /= (N-1-mod(N-1,2))) write(u6,'(A)') '----|-----|----------------------|-------------------------|'
  end do
else
  do k=2,N-1,2
    do q=-k,k
      Ar = real(A(k,q))
      Ai = aimag(A(k,q))

      write(u6,'((1x,I2,1x,A),(1x,I3,1x,A),SP,ES21.14,1x,ES21.14,A)') k,'|',q,'| ',Ar,Ai,' *I |'

    end do
    if (k /= (N-1-mod(N-1,2))) write(u6,'(A)') '----|-----|----------------------|-------------------------|'
  end do
end if

write(u6,'(2A)') repeat('-',59),'|'

end subroutine print_cfp_naoya
