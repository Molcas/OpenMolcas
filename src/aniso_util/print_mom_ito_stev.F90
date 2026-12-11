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

subroutine print_MOM_ITO_stev(n,B,print_all)

use Definitions, only: wp, iwp, u6

implicit none
integer(kind=iwp), intent(in) :: n ! dimension of the pseudospin
real(kind=wp), intent(in) :: B(3,n,-n:n) ! real and imaginary CF parameters, for x,y,z
logical(kind=iwp), intent(in) :: print_all
integer(kind=iwp) :: iq, k, kmax, q
real(kind=wp) :: f, knm(12,0:12)

call set_knm(knm)
write(u6,'(/)')
write(u6,'(A)') repeat('*',80)
write(u6,'(A)') 'The magnetic moment is decomposed in Stev ITO:'
write(u6,'(A)') '   Hcf = SUM_{k,q} * [ B(k,q) * O(k,q) ];'
write(u6,'(A)') 'where:'
write(u6,'(A)') '   O(k,q) =  Extended Stevens Operators (ESO) as defined in:'
write(u6,'(10x,A)') '1. Rudowicz, C.; J.Phys.C: Solid State Phys.,18(1985) 1415-1430.'
write(u6,'(10x,A)') '2. Implemented in the "EasySpin" function in MATLAB, www.easyspin.org.'
write(u6,'(A)') '   k - the rank of the ITO, = 1, 3, 5, 7, 9, 11.'
write(u6,'(A)') '   q - the component of the ITO, = -k, -k+1, ... 0, 1, ... k;'
if ((n-1) > 12) then
  write(u6,'(A)') 'k = 12 may not be the highest rank of the ITO for this case, but it'
  write(u6,'(A)') 'is the maximal k implemented in the "EasySpin" function in MATLAB.'
end if
write(u6,'(A)') 'Knm are proportionality coefficients between the ESO and operators defined in'
write(u6,'(A)') 'J. Chem. Phys., 137, 064112 (2012).'
write(u6,'(2A)') repeat('-',96),'|'
write(u6,'(A)') '  k |  q  |    (K)^2    |        B(k,q) - X     |        B(k,q) - Y     |        B(k,q) - Z     |'
if ((n-1) > 12) then
  kmax = 12
else
  kmax = n-1
end if

if (print_all) then

  do k=1,kmax
    write(u6,'(A)') '----|-----|-------------|-----------------------|-----------------------|-----------------------|'
    do q=-k,k
      iq = abs(q)
      f = knm(k,iq)*knm(k,iq)
      write(u6,'((1x,I2,1x,A),(1x,I3,1x,A),F11.2,2x,A,3(ES22.14,1x,A))') k,'|',q,'|',f,'|',B(1,k,q),'|',B(2,k,q),'|',B(3,k,q),'|'
    end do
  end do

else

  do k=1,kmax,2
    write(u6,'(A)') '----|-----|-------------|-----------------------|-----------------------|-----------------------|'
    do q=-k,k
      iq = abs(q)
      f = knm(k,iq)*knm(k,iq)
      write(u6,'((1x,I2,1x,A),(1x,I3,1x,A),F11.2,2x,A,3(ES22.14,1x,A))') k,'|',q,'|',f,'|',B(1,k,q),'|',B(2,k,q),'|',B(3,k,q),'|'
    end do
  end do

end if
write(u6,'(2A)') repeat('-',96),'|'

end subroutine print_MOM_ITO_stev
