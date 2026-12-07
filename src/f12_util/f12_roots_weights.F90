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

module F12_Roots_Weights

use Constants, only: Zero, Half, Pi
use Definitions, only: wp, iwp

implicit none
private

public :: F12_GG_RootsWeights, F12_GGR_RootsWeights

contains

! "Roots" and "weights" for a contracted Gaussian-geminal kernel,
! expressed in the conventions of the Rys machinery in rys_util:
!
!   * after ModU2 the Coulomb code holds U2 = t**2/(Zeta+Eta), and
!     vCff2D builds B00 = U2/2, B10 = (1-Eta*U2)/(2*Zeta),
!     PAQP = PA + Eta*U2*(Q-P), ...
!   * the weight is stored in the z-component xyz2D(:,3,0,0)
!   * RysEF multiplies the assembled 2D products by PreFct.
!
! For the kernel exp(-w*r12**2) the 2D recurrences are *exact* with a
! single "root" (no quadrature), with
!
!   D   = Zeta*Eta + w*(Zeta+Eta)
!   U2  = w/D
!   Wgh = c * sqrt(pi)*Zeta*Eta/(2*D**(3/2)) * exp(-Zeta*Eta*w*|P-Q|**2/D)
!
! and PreFct = KappaAB*KappaCD, where Kappa = sqrt(2)*pi**(5/4)*E_AB/Zeta
! (see DoZeta). A contracted geminal therefore needs nGem "roots",
! independent of the angular momentum.
subroutine F12_GG_RootsWeights(Zeta,Eta,P,Q,rKapab,rKapcd,nT,nG,W,C,U2,Wgh,Fact)

  integer(kind=iwp), intent(in) :: nT, nG
  real(kind=wp), intent(in) :: Zeta(nT), Eta(nT), P(nT,3), Q(nT,3), rKapab(nT), rKapcd(nT), W(nG), C(nG)
  real(kind=wp), intent(out) :: U2(nG,nT), Wgh(nG,nT), Fact(nT)
  integer(kind=iwp) :: iG, iT
  real(kind=wp) :: D, PQ2, SqPi, ZE

  SqPi = sqrt(Pi)
  do iT=1,nT
    ZE = Zeta(iT)*Eta(iT)
    PQ2 = (P(iT,1)-Q(iT,1))**2+(P(iT,2)-Q(iT,2))**2+(P(iT,3)-Q(iT,3))**2
    do iG=1,nG
      D = ZE+W(iG)*(Zeta(iT)+Eta(iT))
      U2(iG,iT) = W(iG)/D
      Wgh(iG,iT) = C(iG)*Half*SqPi*ZE/(D*sqrt(D))*exp(-ZE*W(iG)*PQ2/D)
    end do
    Fact(iT) = rKapab(iT)*rKapcd(iT)
  end do

end subroutine F12_GG_RootsWeights

!***********************************************************************
!
! Roots and weights for the kernel  sum_g c_g exp(-w_g r12**2)/r12.
!
! With 1/r = 2/sqrt(pi) int_0^inf exp(-u**2 r**2) du the kernel becomes
! a Gaussian geminal of exponent w+u**2. Substituting
! t**2 = u**2/(sigma+u**2), rho = Zeta*Eta/(Zeta+Eta), sigma = rho+w,
! the u-integral turns into a standard Rys quadrature in t with
!
!   T'  = rho**2*|P-Q|**2/sigma
!   U2  = (w + rho*t_k**2)/(sigma*(Zeta+Eta))       (linear in t**2)
!   Wgh = c * Zeta*Eta/((Zeta+Eta)**(3/2)*sigma) * exp(-rho*w*|P-Q|**2/sigma) * w_k(T')
!
! and PreFct = KappaAB*KappaCD. Since U2 is linear in t**2 the Coulomb
! number of roots, nRysC = (la+lb+lc+ld+2)/2, is exact for each
! geminal primitive. For w = 0 this reduces to TERI + ModU2.
!
! Root ordering: ir = k + nRysC*(g-1), i.e. U2(nRysC,nG,nT).
! Arg(nG,nT) is scratch supplied by the caller (no allocation here:
! Seward hands almost all free memory to its integral scratch).
subroutine F12_GGR_RootsWeights(la,lb,lc,ld,Zeta,Eta,P,Q,rKapab,rKapcd,nT,nG,W,C,nRysC,U2,Wgh,Fact,Arg)

  use Gateway_global, only: NoTab

  integer(kind=iwp), intent(in) :: la, lb, lc, ld, nT, nG, nRysC
  real(kind=wp), intent(in) :: Zeta(nT), Eta(nT), P(nT,3), Q(nT,3), rKapab(nT), rKapcd(nT), W(nG), C(nG)
  real(kind=wp), intent(out) :: U2(nRysC,nG,nT), Wgh(nRysC,nG,nT), Fact(nT), Arg(nG,nT)
  integer(kind=iwp) :: iG, iT
  real(kind=wp) :: PQ2, Rho, Sigma, Tmp, ZpE
  integer(kind=iwp), parameter :: MaxTab = 9

  do iT=1,nT
    ZpE = Zeta(iT)+Eta(iT)
    Rho = Zeta(iT)*Eta(iT)/ZpE
    PQ2 = (P(iT,1)-Q(iT,1))**2+(P(iT,2)-Q(iT,2))**2+(P(iT,3)-Q(iT,3))**2
    do iG=1,nG
      Sigma = Rho+W(iG)
      Arg(iG,iT) = Rho**2*PQ2/Sigma
    end do
    Fact(iT) = rKapab(iT)*rKapcd(iT)
  end do

  ! Standard Rys roots (t**2) and weights for all nG*nT arguments, as in
  ! Rys: tabulated (vRysRW) when possible, otherwise generated (RtsWgh,
  ! accurate to ~1e-12 only). MaxTab mirrors MaxRys in the non-exported
  ! module vRys_RW. For nRysC = 1 and la+lb+lc+ld = 0 vRysRW returns no
  ! root, which is not needed then; U2 is zeroed for safety.
  U2(:,:,:) = Zero
  if ((nRysC > MaxTab) .or. NoTab) then
    call RtsWgh(Arg,nG*nT,U2,Wgh,nRysC,0)
  else
    call vRysRW(la,lb,lc,ld,Arg,U2,Wgh,nG*nT,nRysC,0)
  end if

  do iT=1,nT
    ZpE = Zeta(iT)+Eta(iT)
    Rho = Zeta(iT)*Eta(iT)/ZpE
    PQ2 = (P(iT,1)-Q(iT,1))**2+(P(iT,2)-Q(iT,2))**2+(P(iT,3)-Q(iT,3))**2
    do iG=1,nG
      Sigma = Rho+W(iG)
      Tmp = C(iG)*Zeta(iT)*Eta(iT)/(ZpE*sqrt(ZpE)*Sigma)*exp(-Rho*W(iG)*PQ2/Sigma)
      U2(:,iG,iT) = (W(iG)+Rho*U2(:,iG,iT))/(Sigma*ZpE)
      Wgh(:,iG,iT) = Tmp*Wgh(:,iG,iT)
    end do
  end do

end subroutine F12_GGR_RootsWeights

end module F12_Roots_Weights
