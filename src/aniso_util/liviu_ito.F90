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

subroutine Liviu_ITO(n,k,q,O,W,redME)
! generate O, W as in previous Stewens_matrixel function:
! redME =  ratio between Naoya's and Liviu operators

use Constants, only: cOne
use Definitions, only: wp, iwp

implicit none
integer(kind=iwp), intent(in) :: n, k, q
complex(kind=wp), intent(out) :: O(n,n), W(n,n), redME
real(kind=wp) :: C0, CR

call coeff_redus_sub(n,k,CR)
call ITO(n,k,q,C0,O,W)
redME = C0*CR*cOne
W(:,:) = redME*W(:,:)
O(:,:) = redME*O(:,:)

end subroutine Liviu_ITO
