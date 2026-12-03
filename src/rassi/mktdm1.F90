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

subroutine MKTDM1(MPLET1,MSPROJ1,MPLET2,MSPROJ2,MAPORB,NASHT,GAA,GAB,GBA,GBB,TDM1,TSDM1,WTDM1)
! Given the spin blocks of the 1-particle transition density matrix
! between two states (from SD_TDM1_Spin or DMRG_TDM1_Spin), form
! (1) the spin-summed 1-particle transition density matrix
! (2) the spin transition density matrix
! (3) the WE-reduced transition spin density matrix
! in the biorthonormal active orbital basis, in external order.

use wigner_util, only: dclebs
use Constants, only: Zero, One, Two, Half
use Definitions, only: wp, iwp, u6

implicit none
integer(kind=iwp), intent(in) :: MPLET1, MSPROJ1, MPLET2, MSPROJ2, MAPORB(*), NASHT
real(kind=wp), intent(in) :: GAA(NASHT,NASHT), GAB(NASHT,NASHT), GBA(NASHT,NASHT), GBB(NASHT,NASHT)
real(kind=wp), intent(out) :: TDM1(NASHT,NASHT), TSDM1(NASHT,NASHT), WTDM1(NASHT,NASHT)
integer(kind=iwp) :: IORB, ISORB, ITABS, IUABS, JORB, JSORB
real(kind=wp) :: CGCOEF, FACT, RED, S1, S2, SM, SM1, SM2, TMATEL

! Create a scalar, and an WE-reduced spin, transition density matrix.
! The scalar matrix is simply the usual spin-summed density matrix.
! The WE-reduced matrix is the one defined through Wigner-Eckarts thm:
!  <A S1 M1 | T[K]_Q |B S2 M2>
!                   = FACT*CG(S2 M2 K Q;S1 M1)*<A S1 || T[K] ||B S2>
! i.e. with the usual Clebsch-Gordan factor, and a prefactor
!   FACT=(-1)**(MAX(S1,S2)-S1)/SQRT(2*S1+1)
S1 = Half*real(MPLET1-1,kind=wp)
S2 = Half*real(MPLET2-1,kind=wp)
SM1 = Half*real(MSPROJ1,kind=wp)
SM2 = Half*real(MSPROJ2,kind=wp)
do IORB=1,NASHT
  ISORB = 2*IORB-1
  do JORB=1,NASHT
    JSORB = 2*JORB-1
    ! Position determined by active orbital index in external order:
    ITABS = MAPORB(ISORB)
    IUABS = MAPORB(JSORB)

    !> scalar TDM
    TDM1(ITABS,IUABS) = GAA(IORB,JORB)+GBB(IORB,JORB)
    !> spin TDM
    TSDM1(ITABS,IUABS) = GAA(IORB,JORB)-GBB(IORB,JORB)

    ! Clebsch-Gordan coefficient:
    SM = SM1-SM2
    FACT = One/sqrt(real(MPLET1,kind=wp))
    if (MPLET1 == MPLET2-2) FACT = -FACT
    CGCOEF = FACT*DCLEBS(S2,One,S1,SM2,SM,SM1)
    ! Spin tensor component matrix element
    if (MSPROJ2 == MSPROJ1+2) then
      TMATEL = sqrt(Two)*GBA(IORB,JORB)
    else if (MSPROJ2 == MSPROJ1-2) then
      TMATEL = -sqrt(Two)*GAB(IORB,JORB)
    else if (MSPROJ2 == MSPROJ1) then
      TMATEL = Half*(GBB(IORB,JORB)-GAA(IORB,JORB))
    end if
    ! Thus obtain reduced matrix element from Wigner-Eckart theorem:
    RED = Zero
    if (CGCOEF /= Zero) then
      RED = TMATEL/CGCOEF
    else
      if (abs(TMATEL) > 1.0e-12_wp) then
        call WarningMessage(1,'A possible bug was detected.')
        write(u6,*) ' WARNING: Non-zero matrix element computed'
        write(u6,*) ' which should be zero by spin symmetry!'
        write(u6,*) '              Spins S1, S2:',S1,S2
        write(u6,*) ' Spin projections SM1, SM2:',SM1,SM2
        write(u6,*) '    Operator has S=1.0, SM:',SM
        write(u6,*) ' Clebsch-Gordan:',CGCOEF
        write(u6,*) ' Size is TMATEL=',TMATEL
      end if
    end if

    !> W-reduced TDM
    WTDM1(ITABS,IUABS) = RED

  end do
end do

end subroutine MKTDM1
