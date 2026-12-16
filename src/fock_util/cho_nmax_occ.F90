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

function Cho_Nmax_Occ(nSym,nBas,nDen,pNocc) result(Nmax)
!***********************************************************************
!  Purpose: the largest number of basis functions of an irrep with
!           occupied orbitals in at least one of the nDen densities.
!
!  The symmetry block 1 of the vectors of compound symmetry 1 is
!  enlarged to hold the exchange intermediate X(p,Js) of the occupied
!  irreps. CHOSCF_MEM sizes it, and CHO_FOCKTWO and CHO_FOCKTWO_RED
!  lay it out, with this one value.
!
!  nSym          : in, number of irreps
!  nBas(nSym)    : in, number of basis functions per irrep
!  nDen          : in, number of densities
!  pNocc(nDen)   : in, pointers to the number of occupied orbitals
!                  per irrep (pNocc(iDen)%I1(1:nSym)) of each density
!  Cho_Nmax_Occ  : result, max nBas(iSym) over the irreps with
!                  pNocc(iDen)%I1(iSym) /= 0 for some iDen (0 if none)
!***********************************************************************

use Data_Structures, only: Integer_Pointer
use Definitions, only: iwp

implicit none
integer(kind=iwp) :: Nmax
integer(kind=iwp), intent(in) :: nSym, nBas(nSym), nDen
type(Integer_Pointer), intent(in) :: pNocc(nDen)
integer(kind=iwp) :: iDen, iSym
logical(kind=iwp) :: Occ

Nmax = 0
do iSym=1,nSym
  Occ = .false.
  do iDen=1,nDen
    Occ = Occ .or. (pNocc(iDen)%I1(iSym) /= 0)
  end do
  if (Occ) Nmax = max(Nmax,nBas(iSym))
end do

end function Cho_Nmax_Occ
