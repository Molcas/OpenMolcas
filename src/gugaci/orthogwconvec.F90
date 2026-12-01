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
! Copyright (C) 2007,2009, Bingbing Suo                                *
!***********************************************************************

subroutine orthogwconvec()

use gugaci_global, only: LuCiVec, mth_eigen, nci_dim, vector1, vector2
use Definitions, only: iwp

implicit none
integer(kind=iwp) :: i

!rewind(nf7)
do i=1,mth_eigen-1
  !read(nf7) vector2(1:nci_dim)
  call read_ml(lucivec,vector1,nci_dim,i)
  call orth_ab(nci_dim,vector1,vector2)
end do
call norm_a(nci_dim,vector1)

!...end of orthogwconvec

end subroutine orthogwconvec
