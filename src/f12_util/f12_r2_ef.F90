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

!***********************************************************************
! Assemble [e0|r12**2 GG|f0] from the raised 2D integrals E (dimensions
! nabMax+2, ncdMax+2). Along direction d, with p = x1-A, q = x2-C,
! k = A-C:  (p-q+k)**2 = p**2 - 2pq + q**2 + 2k(p-q) + k**2, i.e.
!   R_d(a,c) = E_d(a+2,c) - 2E_d(a+1,c+1) + E_d(a,c+2)
!              + 2k_d(E_d(a+1,c) - E_d(a,c+1)) + k_d**2 E_d(a,c)
! and the integral is PreFct * sum_roots (R_x E_y E_z + E_x R_y E_z + E_x E_y R_z).
! Output layout and component ordering as in RysEF (nT quartets written,
! leading dimension nArg).
subroutine F12_R2_EF(E,nRys,nArg,nT,neMin,neMax,nfMin,nfMax,CoorAC,EFInt,meMin,meMax,mfMin,mfMax,PreFct)

use Index_Functions, only: C3_Ind
use Constants, only: Zero, Two
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: nRys, nArg, nT, neMin, neMax, nfMin, nfMax, meMin, meMax, mfMin, mfMax
real(kind=wp), intent(in) :: E(nRys,nT,3,0:neMax+2,0:nfMax+2), CoorAC(3,2), PreFct(nT)
real(kind=wp), intent(inout) :: EFInt(nArg,meMin:meMax,mfMin:mfMax)
integer(kind=iwp) :: Inde, Indf, iT, ixe, ixf, iye, iyf, ize, izf, le, lf
real(kind=wp) :: k(3)

k(:) = CoorAC(:,1)-CoorAC(:,2)
EFInt(1:nT,:,:) = Zero
do lf=nfMin,nfMax
  do ixf=lf,0,-1
    do iyf=lf-ixf,0,-1
      izf = lf-ixf-iyf
      Indf = C3_Ind(lf,ixf,izf)-1
      if ((Indf < mfMin) .or. (Indf > mfMax)) cycle
      do le=neMin,neMax
        do ixe=le,0,-1
          do iye=le-ixe,0,-1
            ize = le-ixe-iye
            Inde = C3_Ind(le,ixe,ize)-1
            if ((Inde < meMin) .or. (Inde > meMax)) cycle
            do iT=1,nT
              EFInt(iT,Inde,Indf) = PreFct(iT)*sum(R(1,ixe,ixf)*E(:,iT,2,iye,iyf)*E(:,iT,3,ize,izf) &
                                                   +E(:,iT,1,ixe,ixf)*R(2,iye,iyf)*E(:,iT,3,ize,izf) &
                                                   +E(:,iT,1,ixe,ixf)*E(:,iT,2,iye,iyf)*R(3,ize,izf))
            end do
          end do
        end do
      end do
    end do
  end do
end do

contains

! (r12)^2 assembled from the shifted 2D integrals E (direction d): the
! r12^2 factor of Kernel_R2_GG, R = sum of the binomial terms below
function R(d,ia,ic)
  real(kind=wp) :: R(nRys)
  integer(kind=iwp), intent(in) :: d, ia, ic
  R(:) = E(:,iT,d,ia+2,ic)-Two*E(:,iT,d,ia+1,ic+1)+E(:,iT,d,ia,ic+2)+Two*k(d)*(E(:,iT,d,ia+1,ic)-E(:,iT,d,ia,ic+1)) &
         +k(d)**2*E(:,iT,d,ia,ic)
end function R

end subroutine F12_R2_EF
