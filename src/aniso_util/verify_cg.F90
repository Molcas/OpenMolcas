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

subroutine verify_CG(N)

use wigner_util, only: wcg_real
use Constants, only: Zero, One, Two, Half
use Definitions, only: wp, iwp, u6

implicit none
integer(kind=iwp), intent(in) :: n
integer(kind=iwp) :: k, m1, m2, q
real(kind=wp) :: CG_A, CG_B, CG_C, CG_D, CG_E, CG_F, CG_G, CG_H, mf, rfE, rfG, rJ, rK, rM1, rM2, rQ
logical(kind=iwp) :: prn

!2J = n-1
rJ = real(n-1,kind=wp)*Half

do k=1,n-1
  do q=0,k
    rK = real(k,kind=wp)
    rQ = real(q,kind=wp)

    do m1=1,n
      do m2=1,n
        ! real value for the projections:
        rM1 = -rJ+real(m1-1,kind=wp)
        rM2 = -rJ+real(m2-1,kind=wp)

        mf = (-1)**nint(rK,kind=iwp)
        ! (a , alpha, b, beta,    c,  gamma)
        CG_A = wcg_real(rJ,rM2,rK,rQ,rJ,rM1)
        CG_B = wcg_real(rK,rQ,rJ,rM2,rJ,rM1)
        CG_C = wcg_real(rJ,-rM2,rK,-rQ,rJ,-rM1)
        CG_D = wcg_real(rK,-rQ,rJ,-rM2,rJ,-rM1)

        rfE = ((-1)**(rJ-rM2))*(sqrt(real(n,kind=wp)/(Two*rK+One)))
        CG_E = wcg_real(rJ,rM2,rJ,-rM1,rK,-rQ)
        CG_F = wcg_real(rJ,rM1,rJ,-rM2,rK,rQ)

        rfG = (-1)**(rK+rQ)
        CG_G = wcg_real(rJ,-rM1,rK,rQ,rJ,-rM2)
        CG_H = wcg_real(rK,-rQ,rJ,rM1,rJ,rM2)

        prn = (CG_A /= Zero) .or. (CG_B /= Zero) .or. (CG_C /= Zero) .or. (CG_D /= Zero) .or. (CG_E /= Zero) .or. &
              (CG_F /= Zero) .or. (CG_G /= Zero) .or. (CG_H /= Zero)

        if (prn) write(u6,'(A,1x,8F12.6)') 'n,k,q,CG:',CG_A,mf*CG_B,mf*CG_C,CG_D,rfE*CG_E,rfE*CG_F,rfG*CG_G,rfG*CG_H

      end do
    end do

  end do
end do

end subroutine verify_CG
