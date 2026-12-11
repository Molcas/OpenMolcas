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

subroutine init_canonical()

use Index_Functions, only: nTri_Elem
use gugaci_global, only: ican_a, ican_b, max_orb
use Definitions, only: iwp

implicit none
integer(kind=iwp) :: i, l1, l2

!=======================================================================
! calculate the canonical order for index transform

l1 = max_orb
l2 = nTri_Elem(max_orb)
do i=1,l1
  ican_a(i) = nTri_Elem(i-1)
end do
do i=1,l2
  ican_b(i) = nTri_Elem(i-1)
end do

end subroutine init_canonical
