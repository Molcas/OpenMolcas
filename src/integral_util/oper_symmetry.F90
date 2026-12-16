!***********************************************************************
! This file is part of OpenMolcas.                                     *
!                                                                      *
! OpenMolcas is free software; you can redistribute it and/or modify   *
! it under the terms of the GNU Lesser General Public License, v. 2.1. *
! OpenMolcas is distributed in the hope that it will be useful, but it *
! is provided "as is" and without any express or implied warranties.   *
! For more details see the full text of the license in the file        *
! LICENSE or in <http://www.gnu.org/licenses/>.                        *
!                                                                      *
! Copyright (C) 1991,2026, Roland Lindh                                *
!***********************************************************************

module Oper_Symmetry
!***********************************************************************
!                                                                      *
! Symmetry labels and characters of the operator components.           *
!                                                                      *
! A symmetry label is a set of irreps, bit i-1 set for irrep i (bit 0  *
! is the totally symmetric irrep). Labels are multiplied with MltLbl   *
! (all products of the irreps of the two sets) and joined with ior.    *
! A character is the parity mask of a Cartesian monomial: bit 0, 1, 2  *
! set if x, y, z appear to an odd power, restricted to the coordinates *
! that some operation of the group changes sign of (iChBas).           *
!                                                                      *
! Used by Drv1El, and by Ener and EPerm for their field integrals.     *
!***********************************************************************

use Symmetry_Info, only: iChBas
use Constants, only: Zero
use Definitions, only: wp, iwp

implicit none
private

integer(kind=iwp), external :: IrrFnc, MltLbl

public :: iChAng, iChCart, iChMon, iSymAng, iSymCart, iSymCrd, iSymMon, iSymOrb, iSymPol

contains

! Irrep of the Cartesian coordinate k (x, y, z for k = 1, 2, 3), i.e.
! of d/dr_k.

function iSymCart(k)

  integer(kind=iwp) :: iSymCart
  integer(kind=iwp), intent(in) :: k

  iSymCart = 2**IrrFnc(2**(k-1))

end function iSymCart

! Character of the Cartesian coordinate k.

function iChCart(k)

  integer(kind=iwp) :: iChCart
  integer(kind=iwp), intent(in) :: k

  iChCart = iChBas(1+k)

end function iChCart

! Irreps of the shifted coordinate (r-C)_k: those of r_k, plus the
! totally symmetric irrep from the constant -C_k if C_k is nonzero.

function iSymCrd(k,C)

  integer(kind=iwp) :: iSymCrd
  integer(kind=iwp), intent(in) :: k
  real(kind=wp), intent(in) :: C(3)

  iSymCrd = iSymCart(k)
  if (C(k) /= Zero) iSymCrd = ibset(iSymCrd,0)

end function iSymCrd

! Irrep of the monomial x**ix y**iy z**iz.

function iSymMon(ix,iy,iz)

  integer(kind=iwp) :: iSymMon
  integer(kind=iwp), intent(in) :: ix, iy, iz

  iSymMon = 2**IrrFnc(mod(ix,2)+2*mod(iy,2)+4*mod(iz,2))

end function iSymMon

! Character of the monomial x**ix y**iy z**iz.

function iChMon(ix,iy,iz)

  integer(kind=iwp) :: iChMon
  integer(kind=iwp), intent(in) :: ix, iy, iz

  iChMon = mod(ix,2)*iChBas(2)+mod(iy,2)*iChBas(3)+mod(iz,2)*iChBas(4)

end function iChMon

! Irreps of the polynomial (x-C_x)**ix (y-C_y)**iy (z-C_z)**iz, as the
! product of the labels of its factors. A factor (r_k-C_k)**n spans,
! for C_k = 0, the irrep of r_k**n (that of r_k for odd n, the totally
! symmetric one for even n), and for C_k /= 0 and n > 0 the irreps of
! all powers r_k**m, m <= n, i.e. those of (r-C)_k.

function iSymPol(ix,iy,iz,C)

  integer(kind=iwp) :: iSymPol
  integer(kind=iwp), intent(in) :: ix, iy, iz
  real(kind=wp), intent(in) :: C(3)
  integer(kind=iwp) :: iPow(3), k

  iPow(:) = [ix,iy,iz]
  iSymPol = 1
  do k=1,3
    if (iPow(k) == 0) cycle
    if (C(k) /= Zero) then
      iSymPol = MltLbl(iSymPol,iSymCrd(k,C))
    else if (mod(iPow(k),2) /= 0) then
      iSymPol = MltLbl(iSymPol,iSymCart(k))
    end if
  end do

end function iSymPol

! Irreps of the component k of the angular momentum about the gauge
! origin C, L_k = (r-C)_l d/dr_m - (r-C)_m d/dr_l with (k,l,m) cyclic:
! the union of the labels of its two terms.

function iSymAng(k,C)

  integer(kind=iwp) :: iSymAng
  integer(kind=iwp), intent(in) :: k
  real(kind=wp), intent(in) :: C(3)
  integer(kind=iwp) :: l, m

  l = mod(k,3)+1
  m = mod(l,3)+1
  iSymAng = ior(MltLbl(iSymCrd(l,C),iSymCart(m)),MltLbl(iSymCrd(m,C),iSymCart(l)))

end function iSymAng

! Character of the angular momentum component k, that of r_l r_m.

function iChAng(k)

  integer(kind=iwp) :: iChAng
  integer(kind=iwp), intent(in) :: k
  integer(kind=iwp) :: l, m

  l = mod(k,3)+1
  m = mod(l,3)+1
  iChAng = ieor(iChCart(l),iChCart(m))

end function iChAng

! Irreps spanned by the images of a center at C, i.e. by those of the
! monomials 1, x, y, z, xy, xz, yz and xyz whose coordinates are all
! nonzero at C. Operators that are not invariant when C is moved, e.g.
! the field (r-C)/|r-C|**3, are summed over these images by the
! kernels, so their label includes this set.

function iSymOrb(C)

  integer(kind=iwp) :: iSymOrb
  real(kind=wp), intent(in) :: C(3)
  integer(kind=iwp) :: iMon

  iSymOrb = 1
  do iMon=1,7
    if (((C(1) /= Zero) .or. (.not. btest(iMon,0))) .and. ((C(2) /= Zero) .or. (.not. btest(iMon,1))) .and. &
        ((C(3) /= Zero) .or. (.not. btest(iMon,2)))) iSymOrb = ibset(iSymOrb,IrrFnc(iMon))
  end do

end function iSymOrb

end module Oper_Symmetry
